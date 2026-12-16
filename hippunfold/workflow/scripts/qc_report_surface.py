import re

import nibabel as nib
from lib.qc import QCResult
from lib.qc_surface_report import build_surface_report
from lib.utils import setup_logger

log_file = snakemake.log[0] if snakemake.log else None
logger = setup_logger(log_file)


def entities_of(path):
    return dict(re.findall(r"(hemi|label)-([a-zA-Z0-9]+)", path))


def find(paths, entities):
    """Path whose hemi/label entities match"""
    matches = [p for p in paths if entities_of(p) == entities]
    if len(matches) != 1:
        raise ValueError(f"Expected one input for {entities}, found {matches}")
    return matches[0]


warn_checks = snakemake.params.warn_checks
results = [
    QCResult.load(path, warn_checks=warn_checks) for path in snakemake.input.metrics
]
loaded = {}
for path in snakemake.input.stage_metrics:
    r = QCResult.load(path, warn_checks=warn_checks)
    loaded[(r.data["stage"], r.label)] = r
# in processing order
stages = list(snakemake.params.stages)
stage_results = {
    key: loaded[key] for stage in stages for key in loaded if key[0] == stage
}

surfaces = {}
stage_surfaces = {}
for result in results:
    ents = result.entities
    surfaces[result.label] = {
        "midthickness": find(snakemake.input.surf, ents),
        "inner": find(snakemake.input.inner, ents),
        "outer": find(snakemake.input.outer, ents),
        "coords_ap": nib.load(find(snakemake.input.coords_ap, ents)).agg_data(),
        "coords_pd": nib.load(find(snakemake.input.coords_pd, ents)).agg_data(),
    }
    for stage in stages:
        if (stage, result.label) in stage_results:
            paths = [p for p in snakemake.input.stage_surf if f"desc-{stage}_" in p]
            stage_surfaces[(stage, result.label)] = find(paths, ents)

subj_entities = {
    k: v for k, v in snakemake.wildcards.items() if k in ("subject", "session")
}
report = build_surface_report(
    results,
    surfaces,
    stage_results=stage_results,
    stage_surfaces=stage_surfaces,
    entities=subj_entities,
)
report.save(snakemake.output.html)
logger.info(f"Report saved to {snakemake.output.html}")
