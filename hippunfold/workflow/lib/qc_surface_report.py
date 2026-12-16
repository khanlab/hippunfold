"""
HTML report of surface topology and quality (see lib/qc_surface.py), for one
subject: used by the qc_report_surface rule, and by hippunfold-surfqc for the
outputs of earlier hippunfold runs.
"""

import nibabel as nib
import numpy as np
from lib.qc_report import QCReport, fig_to_png
from lib.qc_surface import (
    COMPARE_METRICS,
    DEFAULT_THRESHOLDS,
    DEFECT_MAP_CAPTION,
    DEFECT_TYPES,
    STAGE_DESCS,
    STAGE_LABELS,
    defect_panel,
    defect_table,
    face_geometry,
    plot_distortion,
    plot_histograms,
    unfold_distortion,
)

DESCRIPTION = (
    "Each hippocampal and dentate surface should be a compact, orientable "
    "2-manifold homeomorphic to a closed disk: one connected component, genus 0 "
    "and one boundary loop, so χ = V − E + F = 1. Checks below flag handles, "
    "holes, non-manifold or misoriented elements, self-intersections, poor "
    "triangles, and folded-over or collapsed faces in the unfolded (AP, PD) "
    "mapping. Every defect found is listed, located on the surface, and the "
    "surface is compared before and after processing steps such as repair."
)

CHECKS_HELP = {
    "single_component": "error — the surface is one connected piece.",
    "has_boundary": "error — the surface has at least one boundary loop.",
    "orientable": "error if the surface is non-orientable; warning if some faces are "
    "wound opposite to the rest.",
    "manifold": "warning — no edge with more than 2 faces, no vertex joining "
    "separate fans of faces.",
    "genus": "warning — no handles (g = 0), e.g. from grey matter bridges between "
    "adjacent folds.",
    "holes": "warning — a single boundary loop; holes are free boundaries in the "
    "Laplace-Beltrami solve.",
    "degenerate_faces": "warning — no zero-area or duplicate faces on any surface.",
    "sliver_faces": "warning — no triangle with a min angle below "
    f"{DEFAULT_THRESHOLDS['sliver_angle']:g}° (default) on any surface.",
    "self_intersections": "warning — the midthickness, inner and outer surfaces do "
    "not intersect themselves.",
    "unfold_flipped": "warning — no faces folded over in the unfolded (AP, PD) "
    "mapping.",
    "unfold_collapsed": "warning — no faces with zero unfolded area.",
    "unfold_distortion": "warning — at most "
    f"{DEFAULT_THRESHOLDS['max_distorted_fraction']:.0%} (default) of faces change "
    f"area share by more than {2 ** DEFAULT_THRESHOLDS['distortion_log2']:g}×.",
}

DEFAULT_FOOTER_NOTE = (
    "<p>Failed error checks stop the run after this report is written; use "
    "<code>--qc_warn_only</code> to continue anyway.</p>"
)


def topology_banner(result):
    m = {k: result.metrics[k]["value"] for k in ("V", "E", "F", "chi")}
    c, b, g = (
        result.metrics[k]["value"] for k in ("components", "boundary_loops", "genus")
    )
    disk = c == 1 and b == 1 and g == 0
    verdict = (
        "a disk, as expected"
        if disk
        else f"not a disk ({c} components, {b} boundary loops, genus {g:g})"
    )
    return (
        '<div class="panel" style="margin-top:12px"><p style="font-size:15px;margin:0">'
        f"χ = V − E + F = {m['V']:,} − {m['E']:,} + {m['F']:,} = <b>{m['chi']}</b> "
        f"= 2c − 2g − b with c = {c}, g = {g:g}, b = {b}</p>"
        f'<p class="muted" style="margin:4px 0 0">Topologically {verdict}.</p></div>'
    )


def fmt_topology(r):
    return "{} / {:g} / {}".format(
        r.metrics["chi"]["value"],
        r.metrics["genus"]["value"],
        r.metrics["boundary_loops"]["value"],
    )


def self_intersecting(r):
    return sum(
        v["value"]
        for k, v in r.metrics.items()
        if k.startswith("self_intersecting_faces")
    )


def flipped_unfold(r):
    m = r.metrics.get("unfold_flipped_faces")
    return "–" if m is None else m["value"]


def read_surface(surf):
    """
    (points, faces) from a GIFTI path, or as given. Arrays are found by
    intent, not order: hippunfold v1 wrote the triangles first.
    """
    if isinstance(surf, (tuple, list)):
        points, faces = surf
    else:
        gii = nib.load(surf)
        points = gii.agg_data("NIFTI_INTENT_POINTSET")
        faces = gii.agg_data("NIFTI_INTENT_TRIANGLE")
    return np.asarray(points, dtype=float), np.asarray(faces, dtype=np.int64)


def build_surface_report(
    results,
    surfaces,
    stage_results=None,
    stage_surfaces=None,
    entities=None,
    title="Surface topology and quality",
    description=DESCRIPTION,
    notes_html="",
    footer_note=DEFAULT_FOOTER_NOTE,
    space="corobl",
):
    """
    QCReport of the surface QC results of one subject (one result per hemi
    and label, see lib.qc_surface.compute_qc).

    surfaces maps each result's label (e.g. 'hemi-L label-hipp') to a dict
    with midthickness, inner and outer (GIFTI paths or (points, faces)), and
    coords_ap, coords_pd (arrays, the unfolded mapping).

    stage_results maps (stage, label) to the result of an intermediate stage
    of processing (e.g. isosurf), whose midthickness is stage_surfaces[(stage,
    label)]; the stages are compared with the final surface, in the order
    given.

    notes_html is added below the summary, e.g. to say where the surfaces
    came from; space is that of the surfaces, for the captions.
    """
    stage_results = stage_results or {}
    stage_surfaces = stage_surfaces or {}
    stages = list(dict.fromkeys(s for s, _ in stage_results))

    def stages_of(result):
        """(stage, result) for each intermediate stage of a result, then final"""
        found = [
            (s, stage_results[(s, result.label)])
            for s in stages
            if (s, result.label) in stage_results
        ]
        return found + [("final", result)]

    report = QCReport(title, entities=entities, description=description)
    report.add_summary(
        results,
        extra_columns={
            "χ / g / b": fmt_topology,
            "Defects": lambda r: " → ".join(
                str(sr.metrics["defects"]["value"]) for _, sr in stages_of(r)
            ),
            "Self-intersecting": self_intersecting,
            "Flipped (unfold)": flipped_unfold,
        },
    )
    if notes_html:
        report.summary += notes_html

    for result in results:
        section = report.add_section(result.label, status=result.status)
        section.add_html(topology_banner(result))
        section.add_checks(result)
        section.add_metrics(result)

        surf = surfaces[result.label]
        points, faces = read_surface(surf["midthickness"])
        coords_ap, coords_pd = surf.get("coords_ap"), surf.get("coords_pd")
        defects = result.data["defects"]

        staged = stages_of(result)
        if len(staged) > 1:
            section.add_heading("Before and after surface processing")
            section.add_html(
                '<p class="muted" style="font-size:12px">'
                + "; ".join(
                    f"<b>{STAGE_LABELS.get(s, s)}</b>: {STAGE_DESCS[s]}"
                    for s, _ in staged[:-1]
                )
                + ". Unfolded-mapping checks need the final surface, so are only run "
                "there.</p>"
            )
            section.add_comparison(
                [(STAGE_LABELS.get(s, s), r) for s, r in staged], names=COMPARE_METRICS
            )

        section.add_heading("Defects")
        panels = ""
        for stage, stage_result in staged:
            if stage == "final":
                p, f = points, faces
            else:
                p, f = read_surface(stage_surfaces[(stage, result.label)])
            n = stage_result.metrics["defects"]["value"]
            panels += defect_panel(
                f"{STAGE_LABELS.get(stage, stage)}: {n} defects", stage_result, p, f
            )
        section.add_html(
            f'<div class="panels">{panels}</div>{DEFECT_MAP_CAPTION.format(space=space)}'
        )
        section.add_html(defect_table(defects, result.metrics["defects"]["value"]))
        for stage, stage_result in staged[:-1]:
            section.add_html(
                f'<details class="metrics"><summary>{STAGE_LABELS.get(stage, stage)} '
                f"defects ({stage_result.metrics['defects']['value']})</summary>"
                f"{defect_table(stage_result.data['defects'], stage_result.metrics['defects']['value'])}</details>"
            )

        log_ratio = None
        if coords_ap is not None and coords_pd is not None:
            _, _, flipped, log_ratio = unfold_distortion(
                points, faces, coords_ap, coords_pd
            )
            figs = plot_distortion(
                points, faces, coords_ap, coords_pd, flipped, log_ratio
            )
            ramp_key = (
                '<div class="ramp ramp-div"></div><div class="ramp-labels"><span>¼×</span>'
                "<span>1×</span><span>4×</span></div>"
            )
            panels = "".join(
                f'<div class="panel"><h4>{t}</h4>{ramp_key}<img src="{fig_to_png(fig)}" '
                f'alt="{t}"></div>'
                for t, fig in zip(
                    [
                        "Areal distortion, native (face-on)",
                        "Areal distortion, unfolded (PD →, AP ↑)",
                    ],
                    figs,
                )
            )
            section.add_heading("Unfolded mapping")
            section.add_html(
                f'<div class="panels">{panels}</div><p class="muted" style="font-size:12px">'
                "Colour: each face's share of the unfolded area relative to its share "
                "of the native area. Grey: faces collapsed to zero area. Circles: faces "
                "folded over in the unfolded mapping.</p>"
            )

        min_angles = {}
        for name in ("midthickness", "inner", "outer"):
            if surf.get(name) is None:
                continue
            p, f = (
                (points, faces) if name == "midthickness" else read_surface(surf[name])
            )
            min_angles[name] = face_geometry(p, f)[1]
        section.add_heading("Triangle quality and distortion")
        section.add_figure(
            plot_histograms(
                min_angles,
                log_ratio if log_ratio is not None else np.array([np.nan]),
                DEFAULT_THRESHOLDS["sliver_angle"],
                DEFAULT_THRESHOLDS["distortion_log2"],
            ),
            caption=(
                "Left: smallest angle of each triangle, per surface; dashed line is "
                "the sliver threshold. Right: log2 areal distortion of the unfolded "
                "mapping (collapsed faces excluded); dashed lines mark the distortion "
                "threshold."
            ),
        )

    types_help = "".join(
        f"<dt>{t}</dt><dd>{desc} ({cat})</dd>"
        for t, (cat, desc) in DEFECT_TYPES.items()
    )
    report.footer = (
        "<p><b>Checks</b></p><dl>"
        + "".join(f"<dt>{k}</dt><dd>{v}</dd>" for k, v in CHECKS_HELP.items())
        + "</dl><p><b>Defect types</b></p><dl>"
        + types_help
        + "</dl>"
        + footer_note
    )
    return report
