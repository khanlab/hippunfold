#!/usr/bin/env python3
"""
hippunfold-surfqc: surface QC reports for the outputs of an existing
hippunfold run, of any version (v1.x or v2.x).

Point it at a hippunfold output folder and an empty folder for the results.
It finds the subjects and their final surfaces, then for each subject:

- checks the topology and quality of each surface (as the pipeline's
  desc-surface QC does): Euler characteristic, genus, holes, non-manifold
  and misoriented elements, degenerate, sliver and self-intersecting faces,
  and flipped, collapsed and distorted faces in the unfolded mapping;
- computes the newer surface metrics if the run did not write them (the
  smoothing-based gyrification index, and the legacy native/unfolded area
  ratio, which older versions called gyrification);
- writes an HTML report of the checks, and an interactive surface viewer;

and, over all subjects, a group summary of the checks (HTML and TSV) and a
group surface viewer. The hippunfold output folder is only read.

Older runs keep only the surfaces resampled to an output density (e.g. 8k
or 0p5mm), so the checks run on those, not on the native mesh the pipeline's
own QC checks; see the notes in the reports.
"""

import json
import logging
import sys
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

WORKFLOW_DIR = Path(__file__).resolve().parent / "workflow"
if str(WORKFLOW_DIR) not in sys.path:
    sys.path.insert(0, str(WORKFLOW_DIR))

import nibabel as nib
import numpy as np
from lib.output_layout import scan
from lib.qc_surface_report import read_surface

logger = logging.getLogger("hippunfold-surfqc")

GYRIFICATION_SCALE = 1.5  # mm, as the pipeline's --gyrification_scale default
GYRIFICATION_SIGMA = 1.5  # mm, as gyrification_pooling_sigma
NORM_LIMIT = 5.0  # soft tanh normalization of shape metrics, as the pipeline
METRIC_ORDER = ("thickness", "curvature", "gyrification", "legacygyrification")


def tool_version():
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version("hippunfold")
    except PackageNotFoundError:
        return "unknown"


def gen_parser():
    parser = ArgumentParser(
        prog="hippunfold-surfqc",
        description="Surface topology/quality QC reports, surface viewers and group "
        "summaries for the outputs of an existing hippunfold run (v1.x or v2.x). The "
        "hippunfold output folder is only read; results go to output_dir.",
    )
    parser.add_argument(
        "hippunfold_dir",
        type=Path,
        help="Output folder of a hippunfold run (for v1.x, the folder holding "
        "hippunfold/, or hippunfold/ itself)",
    )
    parser.add_argument(
        "output_dir",
        type=Path,
        help="Folder for the results (a new derivatives folder, outside "
        "hippunfold_dir)",
    )
    parser.add_argument(
        "--participant-label",
        "--participant_label",
        nargs="+",
        help="Subjects to include (without sub-), default all",
    )
    parser.add_argument(
        "--density",
        nargs="+",
        help="Surface densities to check, e.g. 8k (v2) or 0p5mm (v1), or 'all'. "
        "Default: native if written, else 8k or 0p5mm, else the first found",
    )
    parser.add_argument(
        "--space",
        help="Anatomical space of the surfaces, if several were written "
        "(default: corobl, T1w, then T2w)",
    )
    parser.add_argument(
        "--atlas", help="Subfield atlas for the viewers (default: the first found)"
    )
    parser.add_argument(
        "--cores", type=int, default=1, help="Parallel processes (default 1)"
    )
    parser.add_argument(
        "--no-gyrification",
        action="store_true",
        help="Do not compute gyrification metrics missing from the run",
    )
    parser.add_argument(
        "--no-viewer", action="store_true", help="Do not write the surface viewers"
    )
    parser.add_argument(
        "--no-group", action="store_true", help="Do not write the group outputs"
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Write into output_dir even if it already holds results",
    )
    return parser


# --- paths ---


def subj_dir(out, s):
    d = out / f"sub-{s.subject}"
    return d / f"ses-{s.session}" if s.session else d


def surf_prefix(s):
    return f"{s.subject_name}_hemi-{s.hemi}_den-{s.density}_label-{s.label}"


def qc_json_path(out, s):
    return subj_dir(out, s) / "qc" / f"{surf_prefix(s)}_desc-surface_qcmetrics.json"


def metric_path(out, s, metric):
    return subj_dir(out, s) / "metric" / f"{surf_prefix(s)}_{metric}.shape.gii"


def subject_file(out, s, desc, suffix):
    return (
        subj_dir(out, s)
        / "qc"
        / f"{s.subject_name}_den-{s.density}_desc-{desc}_{suffix}"
    )


# --- per surface ---


def unfold_ap_pd(s, flat):
    """
    AP and PD (up to scale and offset) from the points of an unfolded
    surface. In v2, x runs along -PD (mirrored for the right hemisphere) and
    y along -AP; in v1, x runs along -AP and y along PD, for both hemispheres.
    """
    if s.generation == "v1":
        return -flat[:, 0], flat[:, 1]
    return -flat[:, 1], (-flat[:, 0] if s.hemi == "L" else flat[:, 0])


def unfold_surface_v2(s):
    """The unfolded surface, with its points in the v2 convention"""
    flat, faces = read_surface(s.unfold)
    if s.generation == "v1":
        ap, pd = unfold_ap_pd(s, flat)
        flat = np.c_[-pd if s.hemi == "L" else pd, -ap, flat[:, 2]]
    return flat, faces


def unfold_coords(s):
    """
    The unfolded (AP, PD) mapping, in [0, 1]: the Laplace coords if the run
    wrote them at this density, otherwise from the unfolded surface.
    """
    if s.coords_ap is not None and s.coords_pd is not None:
        ap = np.asarray(nib.load(s.coords_ap).agg_data(), float)
        pd = np.asarray(nib.load(s.coords_pd).agg_data(), float)
        return ap, pd, "Laplace coords"
    if s.unfold is None:
        return None, None, "none"
    ap, pd = unfold_ap_pd(s, read_surface(s.unfold)[0])
    ap = (ap - ap.min()) / max(np.ptp(ap), 1e-12)
    pd = (pd - pd.min()) / max(np.ptp(pd), 1e-12)
    return ap, pd, "unfolded surface"


def _save_metric(path, values, structure, meta):
    image = nib.GiftiImage()
    if structure:
        image.meta["AnatomicalStructurePrimary"] = structure
    for k, v in meta.items():
        image.meta[k] = str(v)
    image.add_gifti_data_array(
        nib.gifti.GiftiDataArray(data=np.asarray(values, np.float32))
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    nib.save(image, path)


def gyrification_metrics(s, out, points, faces):
    """
    The viewer's gyrification metrics for a surface: those the run wrote,
    plus the ones computed here when missing. Runs before v2.4 wrote only
    gyrification, which was the native/unfolded area ratio, i.e. what is now
    legacygyrification. Returns ({name: path}, [notes]).
    """
    from lib.gyrification import smoothing_gyrification, vertex_areas

    metrics = dict(s.metrics)
    notes = []
    gii = nib.load(s.midthickness)
    structure = gii.meta.get("AnatomicalStructurePrimary", "")
    meta = {
        "ComputedBy": f"hippunfold-surfqc {tool_version()}",
        "SourceSurface": str(s.midthickness),
    }
    if "legacygyrification" not in metrics:
        if "gyrification" in metrics:
            metrics["legacygyrification"] = metrics.pop("gyrification")
            notes.append(
                "the run's gyrification is the native/unfolded area ratio, shown as "
                "legacygyrification"
            )
        elif s.unfold is not None:
            flat = read_surface(s.unfold)[0]
            ratio = vertex_areas(points, faces) / np.maximum(
                vertex_areas(flat, faces), 1e-12
            )
            path = metric_path(out, s, "legacygyrification")
            _save_metric(
                path, NORM_LIMIT * np.tanh(ratio / NORM_LIMIT), structure, meta
            )
            metrics["legacygyrification"] = path
            notes.append("legacygyrification computed from the unfolded surface")
    if "gyrification" not in metrics:
        sgi = smoothing_gyrification(
            points, faces, scale=GYRIFICATION_SCALE, sigma=GYRIFICATION_SIGMA
        )
        path = metric_path(out, s, "gyrification")
        _save_metric(
            path,
            NORM_LIMIT * np.tanh(sgi / NORM_LIMIT),
            structure,
            {
                **meta,
                "GyrificationScale": GYRIFICATION_SCALE,
                "GyrificationPoolingSigma": GYRIFICATION_SIGMA,
            },
        )
        metrics["gyrification"] = path
        notes.append(
            f"gyrification (smoothing-based) computed on the den-{s.density} "
            "midthickness"
        )
    order = {m: i for i, m in enumerate(METRIC_ORDER)}
    return dict(
        sorted(metrics.items(), key=lambda kv: (order.get(kv[0], 99), kv[0]))
    ), notes


def process_surface(s, out, gyrification=True):
    """QC (and metrics) of one surface; returns what the reports need"""
    from lib.qc_surface import DEFAULT_THRESHOLDS, compute_qc

    surfaces = {}
    for name in ("midthickness", "inner", "outer"):
        path = getattr(s, name)
        if path is not None:
            surfaces[name] = read_surface(path)
    ap, pd, mapping = unfold_coords(s)
    result = compute_qc(
        surfaces, ap, pd, {"hemi": s.hemi, "label": s.label}, DEFAULT_THRESHOLDS
    )
    result.add_data("stage", "final")
    result.add_data(
        "source",
        {
            "density": s.density,
            "space": s.space,
            "unfold_mapping": mapping,
            "midthickness": str(s.midthickness),
        },
    )
    path = qc_json_path(out, s)
    path.parent.mkdir(parents=True, exist_ok=True)
    result.save(path)

    metrics, notes = dict(s.metrics), []
    if gyrification:
        metrics, notes = gyrification_metrics(s, out, *surfaces["midthickness"])
    return {
        "qc": path,
        "mapping": mapping,
        "metrics": metrics,
        "notes": notes,
        "summary": f"{result.status}, {result.metrics['defects']['value']} defects",
    }


# --- reports ---


def source_notes(layout, surfaces, mappings, input_dir):
    import html

    dens = sorted({s.density for s in surfaces})
    spaces = sorted({s.space for s in surfaces})
    resampled = any(d != "native" for d in dens)
    items = [
        (
            "Made by <code>hippunfold-surfqc</code> from the outputs of "
            f"{html.escape(layout.description)} in <code>{html.escape(str(input_dir))}"
            "</code>."
        ),
        "Surfaces: den-"
        + ", ".join(html.escape(d) for d in dens)
        + " in space-"
        + ", ".join(html.escape(x) for x in spaces)
        + "; unfolded mapping from the "
        + " / ".join(sorted(set(mappings)))
        + ".",
    ]
    if resampled:
        items.append(
            "These are the surfaces resampled to an output density, not the native "
            "mesh that the pipeline's own surface QC checks (that mesh is a temporary "
            "file). Resampling the template mesh into each subject adds sliver "
            "triangles and, in tight folds, self-intersections, and the template mesh "
            "has a few interior edges joining two boundary vertices (boundary "
            "chords). Folds in the mapping between native and unfolded space can show "
            "up as self-intersections as well as flipped faces. Compare subjects with "
            "each other rather than with reports from the pipeline."
        )
    return (
        '<div class="card"><p style="margin:0 0 6px"><b>Source</b></p><ul '
        'style="margin:0;padding-left:18px;font-size:13px">'
        + "".join(f"<li>{i}</li>" for i in items)
        + "</ul></div>"
    )


REPORT_DESCRIPTION = (
    "Each hippocampal and dentate surface should be a compact, orientable "
    "2-manifold homeomorphic to a closed disk: one connected component, genus 0 "
    "and one boundary loop, so χ = V − E + F = 1. Checks below flag handles, "
    "holes, non-manifold or misoriented elements, self-intersections, poor "
    "triangles, and folded-over or collapsed faces in the unfolded (AP, PD) "
    "mapping. Every defect found is listed and located on the surface."
)

FOOTER_NOTE = (
    "<p>Made by <code>hippunfold-surfqc</code> for the outputs of an existing run: "
    "the checks are reported, and do not stop anything.</p>"
)


def subject_outputs(subject_surfaces, processed, out, layout, input_dir, viewer):
    """Report, checks TSV and viewer for one subject and density"""
    import csv

    from lib.qc import QCResult, verify
    from lib.qc_surface_report import build_surface_report

    s0 = subject_surfaces[0]
    results, surfaces = [], {}
    for s in subject_surfaces:
        p = processed[s.key]
        r = QCResult.load(p["qc"])
        results.append(r)
        ap, pd, _ = unfold_coords(s)
        surfaces[r.label] = {
            "midthickness": s.midthickness,
            "inner": s.inner,
            "outer": s.outer,
            "coords_ap": ap,
            "coords_pd": pd,
        }
    notes = source_notes(
        layout,
        subject_surfaces,
        [processed[s.key]["mapping"] for s in subject_surfaces],
        input_dir,
    )
    report = build_surface_report(
        results,
        surfaces,
        entities={**s0.subject_entities, "den": s0.density},
        notes_html=notes,
        footer_note=FOOTER_NOTE,
        space=s0.space,
        description=REPORT_DESCRIPTION,
    )
    html_path = subject_file(out, s0, "surface", "qc.html")
    report.save(html_path)

    rows = verify(results, warn_only=True)
    tsv = subject_file(out, s0, "surface", "qcchecks.tsv")
    with open(tsv, "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    if viewer:
        write_viewer(
            subject_surfaces,
            processed,
            subject_file(out, s0, "surfaces", "viewer.html"),
            "Surfaces",
            {**s0.subject_entities, "den": s0.density},
        )
    return html_path


def write_viewer(surfaces, processed, path, title, entities):
    from lib.surface_viewer import SurfaceViewer

    spaces = sorted({s.space for s in surfaces})
    viewer = SurfaceViewer(title, entities=entities, space=", ".join(spaces))
    n = 0
    for s in surfaces:
        if s.unfold is None:
            logger.warning(f"No unfolded surface for {surf_prefix(s)}, not in viewer")
            continue
        viewer.add(
            s.subject_name.removeprefix("sub-"),
            s.hemi,
            s.label,
            s.midthickness,
            unfold_surface_v2(s),
            processed[s.key]["metrics"],
            subfields=s.subfields,
        )
        n += 1
    if n:
        path.parent.mkdir(parents=True, exist_ok=True)
        viewer.save(path)
    return n


def group_outputs(density_surfaces, processed, out, layout, input_dir, density, viewer):
    import os

    from lib.qc import QCResult
    from lib.qc_surface_group import build_group_report, write_group_tsvs

    entries = []
    for s in density_surfaces:
        report = subject_file(out, s, "surface", "qc.html")
        anchor = f"hemi-{s.hemi}-label-{s.label}".lower()
        entries.append(
            {
                "subject": s.subject_name,
                "result": QCResult.load(processed[s.key]["qc"]),
                "href": os.path.relpath(report, out) + f"#{anchor}",
                "surfaces": s,
            }
        )
    notes = source_notes(
        layout,
        density_surfaces,
        [processed[s.key]["mapping"] for s in density_surfaces],
        input_dir,
    )
    report = build_group_report(
        entries,
        entities={"den": density},
        description=(
            "Surface topology and quality of every subject: which checks fail how "
            "often, and which subjects stand out from the rest of the group. Each "
            "subject's report lists and locates every defect."
        ),
        notes_html=notes,
    )
    report.footer = FOOTER_NOTE
    report.save(out / f"group_den-{density}_desc-surface_qc.html")
    write_group_tsvs(
        entries,
        out / f"group_den-{density}_desc-surface_qcmetrics.tsv",
        out / f"group_den-{density}_desc-surface_qcchecks.tsv",
        extra=lambda e: {
            "session": e["surfaces"].session or "n/a",
            "den": e["surfaces"].density,
            "space": e["surfaces"].space,
        },
    )
    if viewer:
        write_viewer(
            density_surfaces,
            processed,
            out / f"group_den-{density}_desc-surfaces_viewer.html",
            "Group surfaces",
            {"den": density},
        )


def write_dataset_description(out, layout, input_dir):
    desc = {
        "Name": "hippunfold-surfqc",
        "BIDSVersion": "1.10.0",
        "DatasetType": "derivative",
        "GeneratedBy": [
            {
                "Name": "hippunfold-surfqc",
                "Version": tool_version(),
                "CodeURL": "https://github.com/khanlab/hippunfold",
                "Description": "Surface QC of the outputs of an existing hippunfold run",
            }
        ],
        "SourceDatasets": [
            {
                "URL": Path(input_dir).resolve().as_uri(),
                "Version": layout.version,
                "Layout": layout.generation,
            }
        ],
    }
    with open(out / "dataset_description.json", "w") as f:
        json.dump(desc, f, indent=2)


def check_output_dir(input_dir, out, overwrite):
    inp = Path(input_dir).resolve()
    o = Path(out).resolve()
    if o == inp or inp in o.parents or o in inp.parents:
        raise SystemExit(
            f"output_dir {out} must be outside the hippunfold folder {input_dir} "
            "(which is only read), and not contain it"
        )
    if o.exists() and any(o.glob("group_*_desc-surface_qc.html")) and not overwrite:
        raise SystemExit(
            f"{out} already holds hippunfold-surfqc results; use --overwrite to "
            "replace them"
        )


def _run_surface(args):
    s, out, gyr = args
    try:
        return s.key, process_surface(s, out, gyr), None
    except Exception as e:  # report and carry on with other surfaces
        logger.exception(f"{surf_prefix(s)} failed")
        return s.key, None, f"{type(e).__name__}: {e}"


def _run_subject(args):
    try:
        return str(subject_outputs(*args)), None
    except Exception as e:
        logger.exception(f"report for {args[0][0].subject_name} failed")
        return None, f"{type(e).__name__}: {e}"


def run(args):
    import matplotlib

    matplotlib.use("Agg")
    check_output_dir(args.hippunfold_dir, args.output_dir, args.overwrite)
    layout = scan(
        args.hippunfold_dir,
        densities=args.density,
        space=args.space,
        atlas=args.atlas,
        participant_label=args.participant_label,
    )
    if not layout.surfaces:
        raise SystemExit(
            f"No surfaces found in {layout.root}"
            + (f" for density {' '.join(args.density)}" if args.density else "")
        )
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    logger.info(
        f"{layout.description} outputs in {layout.root}: "
        f"{len(layout.subjects)} subjects, {len(layout.surfaces)} surfaces, "
        f"densities {', '.join(sorted({s.density for s in layout.surfaces}))}"
    )

    gyr = not args.no_gyrification
    processed, failed = {}, {}
    with ProcessPoolExecutor(max_workers=args.cores) as pool:
        for key, res, err in pool.map(
            _run_surface, [(s, out, gyr) for s in layout.surfaces]
        ):
            name = "_".join(str(k) for k in key if k)
            if err:
                failed[key] = err
                logger.error(f"{name}: {err}")
            else:
                processed[key] = res
                logger.info(f"{name}: {res['summary']}")
    done = [s for s in layout.surfaces if s.key in processed]

    groups = {}
    for s in done:
        groups.setdefault((s.subject, s.session, s.density), []).append(s)
    with ProcessPoolExecutor(max_workers=args.cores) as pool:
        jobs = [
            (g, processed, out, layout, args.hippunfold_dir, not args.no_viewer)
            for g in groups.values()
        ]
        for path, err in pool.map(_run_subject, jobs):
            if err:
                logger.error(err)
            else:
                logger.info(f"wrote {path}")

    if not args.no_group:
        for density in sorted({s.density for s in done}):
            group_outputs(
                [s for s in done if s.density == density],
                processed,
                out,
                layout,
                args.hippunfold_dir,
                density,
                not args.no_viewer,
            )
            logger.info(f"wrote {out / f'group_den-{density}_desc-surface_qc.html'}")
    write_dataset_description(out, layout, args.hippunfold_dir)
    if failed:
        logger.error(f"{len(failed)} surfaces failed; see the messages above")
        return 1
    return 0


def main(argv=None):
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s"
    )
    args = gen_parser().parse_args(argv)
    sys.exit(run(args))


if __name__ == "__main__":
    main()
