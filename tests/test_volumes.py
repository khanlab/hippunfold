import runpy
from pathlib import Path
from types import SimpleNamespace

import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
GEN_VOLUME_SCRIPT = (
    REPO_ROOT / "hippunfold" / "workflow" / "scripts" / "gen_volume_tsv.py"
)
PLOT_SUBFIELDS_SCRIPT = (
    REPO_ROOT / "hippunfold" / "workflow" / "scripts" / "plot_subj_subfields.py"
)
LOOKUP_TSV = REPO_ROOT / "hippunfold" / "resources" / "label_lut" / "subfields_dseg.tsv"


def _write_seg(path: Path, counts: dict[int, int]) -> Path:
    data = np.zeros((4, 4, 4), dtype=np.int16)
    flat = data.ravel()
    pos = 0
    for label, count in counts.items():
        flat[pos : pos + count] = label
        pos += count
    img = nib.Nifti1Image(data, np.diag([2.0, 2.0, 2.0, 1.0]))
    nib.save(img, path)
    return path


def _run_gen_volume(
    segs: list[Path], out_tsv: Path, subject: str = "01"
) -> pd.DataFrame:
    snakemake = SimpleNamespace(
        input=SimpleNamespace(segs=[str(s) for s in segs], lookup_tsv=str(LOOKUP_TSV)),
        output=SimpleNamespace(tsv=str(out_tsv)),
        wildcards={"subject": subject},
    )
    runpy.run_path(str(GEN_VOLUME_SCRIPT), init_globals={"snakemake": snakemake})
    return pd.read_table(out_tsv)


def test_gen_volume_tsv_single_right_hemi(tmp_path):
    seg_r = _write_seg(
        tmp_path
        / "sub-01_hemi-R_space-cropT2w_desc-subfields_atlas-bigbrain_label-hipp_dseg.nii.gz",
        {1: 3, 2: 5},
    )
    df = _run_gen_volume([seg_r], tmp_path / "volumes.tsv")

    assert df["hemi"].tolist() == ["R"]
    assert df["Sub"].tolist() == [3 * 8.0]
    assert df["CA1"].tolist() == [5 * 8.0]


def test_gen_volume_tsv_preserves_hemi_order(tmp_path):
    seg_r = _write_seg(
        tmp_path
        / "sub-01_hemi-R_space-cropT2w_desc-subfields_atlas-bigbrain_label-hipp_dseg.nii.gz",
        {1: 2},
    )
    seg_l = _write_seg(
        tmp_path
        / "sub-01_hemi-L_space-cropT2w_desc-subfields_atlas-bigbrain_label-hipp_dseg.nii.gz",
        {1: 7},
    )
    df = _run_gen_volume([seg_r, seg_l], tmp_path / "volumes.tsv")

    by_hemi = df.set_index("hemi")["Sub"].to_dict()
    assert df["hemi"].tolist() == ["R", "L"]
    assert by_hemi == {"R": 2 * 8.0, "L": 7 * 8.0}


def test_plot_subj_subfields_single_hemi(tmp_path):
    seg_r = _write_seg(
        tmp_path
        / "sub-01_hemi-R_space-cropT2w_desc-subfields_atlas-bigbrain_label-hipp_dseg.nii.gz",
        {1: 3, 2: 5},
    )
    tsv = tmp_path / "volumes.tsv"
    _run_gen_volume([seg_r], tsv)
    png = tmp_path / "volumes.png"

    snakemake = SimpleNamespace(
        input=SimpleNamespace(tsv=str(tsv)),
        output=SimpleNamespace(png=str(png)),
        wildcards={"subject": "01"},
    )
    try:
        ns = runpy.run_path(
            str(PLOT_SUBFIELDS_SCRIPT), init_globals={"snakemake": snakemake}
        )
        assert png.is_file()
        assert ns["subjdf"].columns.tolist() == ["R"]
    finally:
        plt.close("all")


def test_plot_subj_subfields_reordered_hemis(tmp_path):
    seg_r = _write_seg(
        tmp_path
        / "sub-01_hemi-R_space-cropT2w_desc-subfields_atlas-bigbrain_label-hipp_dseg.nii.gz",
        {1: 2},
    )
    seg_l = _write_seg(
        tmp_path
        / "sub-01_hemi-L_space-cropT2w_desc-subfields_atlas-bigbrain_label-hipp_dseg.nii.gz",
        {1: 7},
    )
    tsv = tmp_path / "volumes.tsv"
    _run_gen_volume([seg_r, seg_l], tsv)
    png = tmp_path / "volumes.png"

    snakemake = SimpleNamespace(
        input=SimpleNamespace(tsv=str(tsv)),
        output=SimpleNamespace(png=str(png)),
        wildcards={"subject": "01"},
    )
    try:
        ns = runpy.run_path(
            str(PLOT_SUBFIELDS_SCRIPT), init_globals={"snakemake": snakemake}
        )
        assert png.is_file()
        assert ns["subjdf"].columns.tolist() == ["R", "L"]
        assert ns["subjdf"].loc["Sub", "R"] == 2 * 8.0
        assert ns["subjdf"].loc["Sub", "L"] == 7 * 8.0
    finally:
        plt.close("all")
