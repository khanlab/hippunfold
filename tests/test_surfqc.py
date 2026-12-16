"""hippunfold-surfqc on synthetic v1 and v2 style output folders"""

import json

import nibabel as nib
import numpy as np
import pytest
from lib.output_layout import parse_name, scan

from hippunfold import surfqc


def grid_mesh(nx=12, ny=20):
    """A curved disk: grid of points with a bump, and its flat (unfolded) copy"""
    x, y = np.meshgrid(np.linspace(0, 10, nx), np.linspace(0, 20, ny), indexing="ij")
    flat = np.c_[x.ravel(), y.ravel(), np.zeros(x.size)]
    points = flat.copy()
    points[:, 2] = 2 * np.sin(points[:, 0] / 3) * np.cos(points[:, 1] / 6)
    idx = np.arange(nx * ny).reshape(nx, ny)
    a, b = idx[:-1, :-1].ravel(), idx[1:, :-1].ravel()
    c, d = idx[1:, 1:].ravel(), idx[:-1, 1:].ravel()
    faces = np.r_[np.c_[a, b, c], np.c_[a, c, d]]
    return points, flat, faces


def save_surf(path, points, faces):
    path.parent.mkdir(parents=True, exist_ok=True)
    img = nib.GiftiImage()
    img.meta["AnatomicalStructurePrimary"] = "CortexLeft"
    img.add_gifti_data_array(
        nib.gifti.GiftiDataArray(
            np.asarray(points, np.float32), intent="NIFTI_INTENT_POINTSET"
        )
    )
    img.add_gifti_data_array(
        nib.gifti.GiftiDataArray(
            np.asarray(faces, np.int32), intent="NIFTI_INTENT_TRIANGLE"
        )
    )
    nib.save(img, path)


def save_metric(path, values):
    path.parent.mkdir(parents=True, exist_ok=True)
    img = nib.GiftiImage()
    img.add_gifti_data_array(nib.gifti.GiftiDataArray(np.asarray(values, np.float32)))
    nib.save(img, path)


def save_labels(path, n):
    path.parent.mkdir(parents=True, exist_ok=True)
    img = nib.GiftiImage()
    table = nib.gifti.GiftiLabelTable()
    for key, name, rgba in [(1, "Sub", (1, 0, 0, 1)), (2, "CA1", (0, 1, 0, 1))]:
        lab = nib.gifti.GiftiLabel(key, *rgba)
        lab.label = name
        table.labels.append(lab)
    img.labeltable = table
    img.add_gifti_data_array(
        nib.gifti.GiftiDataArray(
            np.where(np.arange(n) < n // 2, 1, 2).astype(np.int32),
            intent="NIFTI_INTENT_LABEL",
        )
    )
    nib.save(img, path)


def make_v1(root, subjects=("01", "02")):
    """hippunfold v1.x: outputs in hippunfold/, metrics in surf/ with space-T1w,
    gyrification = native/unfolded area ratio, dentate without inner/outer"""
    points, flat, faces = grid_mesh()
    for sub in subjects:
        d = root / "hippunfold" / f"sub-{sub}" / "surf"
        for hemi in "LR":
            for label in ("hipp", "dentate"):
                pre = f"sub-{sub}_hemi-{hemi}_space-T1w_den-0p5mm_label-{label}"
                save_surf(d / f"{pre}_midthickness.surf.gii", points, faces)
                if label == "hipp":
                    for k, name in ((-0.3, "inner"), (0.3, "outer")):
                        save_surf(
                            d / f"{pre}_{name}.surf.gii", points + [0, 0, k], faces
                        )
                    save_metric(d / f"{pre}_thickness.shape.gii", np.ones(len(points)))
                    save_labels(
                        d / f"{pre}_atlas-bigbrain_subfields.label.gii", len(points)
                    )
                save_metric(d / f"{pre}_gyrification.shape.gii", np.ones(len(points)))
                save_surf(
                    d
                    / f"sub-{sub}_hemi-{hemi}_space-unfold_den-0p5mm_label-{label}_midthickness.surf.gii",
                    flat,
                    faces,
                )
                # an unused density
                save_surf(
                    d
                    / f"sub-{sub}_hemi-{hemi}_space-T1w_den-1mm_label-{label}_midthickness.surf.gii",
                    points,
                    faces,
                )
    return root


def make_v2(root, subjects=("01",), with_legacy=True):
    """hippunfold v2.x: metrics in metric/ without space, densities such as 8k"""
    points, flat, faces = grid_mesh()
    for sub in subjects:
        for hemi in "LR":
            for label in ("hipp", "dentate"):
                s = root / f"sub-{sub}" / "surf"
                m = root / f"sub-{sub}" / "metric"
                pre = f"sub-{sub}_hemi-{hemi}_space-T2w_den-8k_label-{label}"
                for k, name in ((-0.3, "inner"), (0, "midthickness"), (0.3, "outer")):
                    save_surf(s / f"{pre}_{name}.surf.gii", points + [0, 0, k], faces)
                save_surf(
                    s
                    / f"sub-{sub}_hemi-{hemi}_space-unfold_den-8k_label-{label}_midthickness.surf.gii",
                    flat,
                    faces,
                )
                mpre = f"sub-{sub}_hemi-{hemi}_den-8k_label-{label}"
                for metric in ["thickness", "curvature", "gyrification"] + (
                    ["legacygyrification"] if with_legacy else []
                ):
                    save_metric(m / f"{mpre}_{metric}.shape.gii", np.ones(len(points)))
                save_labels(
                    m / f"{mpre}_atlas-multihist7_subfields.label.gii", len(points)
                )
                # intermediate file kept by --notemp: ignored
                save_surf(
                    s / f"{pre}_desc-isosurf_midthickness.surf.gii", points, faces
                )
    cfg = root / "config"
    cfg.mkdir(parents=True, exist_ok=True)
    (cfg / "snakebids.yml").write_text("plugins.version.version: 2.2.0\n")
    return root


def test_parse_name():
    assert parse_name("sub-01_hemi-L_den-8k_label-hipp_thickness.shape.gii") == (
        {"sub": "01", "hemi": "L", "den": "8k", "label": "hipp"},
        "thickness",
        ".shape.gii",
    )
    assert parse_name("README.md") == ({}, "README", ".md")
    assert parse_name("sub-01_bad_thickness.shape.gii") is None


def test_scan_v1(tmp_path):
    layout = scan(make_v1(tmp_path))
    assert layout.root == tmp_path / "hippunfold"
    assert layout.version == "unknown"
    assert len(layout.surfaces) == 8  # 2 subjects x 2 hemis x 2 labels
    assert {s.density for s in layout.surfaces} == {"0p5mm"}
    hipp = next(s for s in layout.surfaces if s.label == "hipp")
    assert hipp.space == "T1w"
    assert hipp.inner and hipp.outer and hipp.unfold and hipp.subfields
    assert set(hipp.metrics) == {"thickness", "gyrification"}
    assert hipp.atlas == "bigbrain"
    dentate = next(s for s in layout.surfaces if s.label == "dentate")
    assert dentate.inner is None and dentate.subfields is None
    # hipp before dentate, for each hemi
    assert [s.label for s in layout.surfaces[:2]] == ["hipp", "dentate"]

    assert {s.density for s in scan(tmp_path, densities=["all"]).surfaces} == {
        "0p5mm",
        "1mm",
    }
    assert len(scan(tmp_path, participant_label=["02"]).surfaces) == 4


def test_scan_v2(tmp_path):
    layout = scan(make_v2(tmp_path))
    assert layout.root == tmp_path
    assert layout.version == "2.2.0"
    assert len(layout.surfaces) == 4
    s = layout.surfaces[0]
    assert s.space == "T2w" and s.density == "8k"
    assert s.midthickness.name.endswith("label-hipp_midthickness.surf.gii")
    assert "desc-" not in s.midthickness.name
    assert set(s.metrics) == {
        "thickness",
        "curvature",
        "gyrification",
        "legacygyrification",
    }


def test_scan_not_hippunfold(tmp_path):
    with pytest.raises(FileNotFoundError):
        scan(tmp_path)


def test_run_v1(tmp_path):
    inp = make_v1(tmp_path / "in")
    out = tmp_path / "out"
    with pytest.raises(SystemExit) as exc:
        surfqc.main([str(inp), str(out), "--cores", "2"])
    assert exc.value.code == 0

    qc = out / "sub-01" / "qc"
    assert (qc / "sub-01_den-0p5mm_desc-surface_qc.html").exists()
    assert (qc / "sub-01_den-0p5mm_desc-surfaces_viewer.html").exists()
    checks = (qc / "sub-01_den-0p5mm_desc-surface_qcchecks.tsv").read_text()
    assert "genus" in checks and "unfold_flipped" in checks
    result = json.loads(
        (
            qc / "sub-01_hemi-L_den-0p5mm_label-hipp_desc-surface_qcmetrics.json"
        ).read_text()
    )
    assert result["metrics"]["chi"]["value"] == 1
    assert result["metrics"]["genus"]["value"] == 0
    assert result["metrics"]["unfold_flipped_faces"]["value"] == 0
    assert result["data"]["source"]["unfold_mapping"] == "unfolded surface"

    # v1 gyrification is the legacy one: the new one is computed, not the legacy
    metric = out / "sub-01" / "metric"
    assert (
        metric / "sub-01_hemi-L_den-0p5mm_label-hipp_gyrification.shape.gii"
    ).exists()
    assert not list(metric.glob("*legacygyrification*"))
    viewer = (qc / "sub-01_den-0p5mm_desc-surfaces_viewer.html").read_text()
    assert "legacygyrification" in viewer and "Anatomical · T1w" in viewer

    assert (out / "group_den-0p5mm_desc-surface_qc.html").exists()
    assert (out / "group_den-0p5mm_desc-surfaces_viewer.html").exists()
    rows = (out / "group_den-0p5mm_desc-surface_qcmetrics.tsv").read_text().splitlines()
    assert len(rows) == 1 + 8
    assert rows[0].startswith("subject\tsession\tden\tspace\themi\tlabel\tstatus")
    desc = json.loads((out / "dataset_description.json").read_text())
    assert desc["DatasetType"] == "derivative"

    # the input is only read
    assert not list(inp.rglob("*desc-surface*"))

    # existing results are not overwritten without --overwrite
    with pytest.raises(SystemExit) as exc:
        surfqc.main([str(inp), str(out)])
    assert "overwrite" in str(exc.value.code)


def test_run_v2_no_gyrification_needed(tmp_path):
    inp = make_v2(tmp_path / "in")
    out = tmp_path / "out"
    with pytest.raises(SystemExit) as exc:
        surfqc.main([str(inp), str(out), "--no-viewer"])
    assert exc.value.code == 0
    assert not (out / "sub-01" / "metric").exists()  # both gyrifications present
    assert not list(out.rglob("*viewer.html"))
    assert (out / "group_den-8k_desc-surface_qc.html").exists()


def test_legacy_computed_when_missing(tmp_path):
    inp = make_v2(tmp_path / "in", with_legacy=False)
    # no gyrification at all
    for p in inp.rglob("*gyrification.shape.gii"):
        p.unlink()
    out = tmp_path / "out"
    with pytest.raises(SystemExit):
        surfqc.main([str(inp), str(out), "--no-group", "--no-viewer"])
    metric = out / "sub-01" / "metric"
    legacy = nib.load(
        metric / "sub-01_hemi-L_den-8k_label-hipp_legacygyrification.shape.gii"
    )
    values = legacy.agg_data()
    # native area >= flat area for a bumped disk (less the soft tanh normalization)
    assert np.all(values >= 5 * np.tanh(1 / 5) - 1e-6) and values.mean() > 1
    assert legacy.meta["ComputedBy"].startswith("hippunfold-surfqc")
    assert (metric / "sub-01_hemi-L_den-8k_label-hipp_gyrification.shape.gii").exists()


def test_parser_needs_only_stdlib():
    """the docs (sphinx-argparse) exec the CLI module without __file__, and
    without the workflow's dependencies"""
    code = open(surfqc.__file__).read()
    namespace = {"__name__": "docs"}
    exec(compile(code, "surfqc.py", "exec"), namespace)  # noqa: S102
    assert namespace["gen_parser"]().prog == "hippunfold-surfqc"
    imports = [
        line.split()[1]
        for line in code.splitlines()
        if line.startswith(("import ", "from "))
    ]
    assert set(imports) <= {"logging", "sys", "argparse", "pathlib"}


@pytest.mark.parametrize("inside", ["same", "inside"])
def test_output_must_be_outside_input(tmp_path, inside):
    inp = make_v2(tmp_path / "in")
    out = inp if inside == "same" else inp / "derivatives" / "surfqc"
    with pytest.raises(SystemExit) as exc:
        surfqc.main([str(inp), str(out)])
    assert "outside" in str(exc.value.code)


@pytest.mark.parametrize(
    ("generation", "hemi", "ap", "pd"),
    [
        # values at the points (1, 0) and (0, 1)
        # v1: x along -AP, y along PD, both hemispheres
        ("v1", "L", [-1, 0], [0, 1]),
        ("v1", "R", [-1, 0], [0, 1]),
        # v2: y along -AP, x along -PD (mirrored for R)
        ("v2", "L", [0, -1], [-1, 0]),
        ("v2", "R", [0, -1], [1, 0]),
    ],
)
def test_unfold_axes(generation, hemi, ap, pd):
    """AP and PD from an unfolded surface, and its points in the v2 convention"""
    from lib.output_layout import Surfaces

    s = Surfaces("01", None, hemi, "hipp", "8k", "T1w", None, generation=generation)
    flat = np.array([[1.0, 0, 0], [0, 1.0, 0]])  # unit x, unit y
    from lib.surfqc import unfold_ap_pd

    got_ap, got_pd = unfold_ap_pd(s, flat)
    assert got_ap.tolist() == ap and got_pd.tolist() == pd
