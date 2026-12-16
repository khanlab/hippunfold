# Surface QC of existing runs (hippunfold-surfqc)

`hippunfold-surfqc` makes the surface QC reports and surface viewers of the
current version (see [QC](../outputs/QC.md)) for the outputs of an existing
hippunfold run, of any version (v1.x or v2.x), without running hippunfold
again. Point it at the run's output folder and a new folder for the results:

    hippunfold-surfqc /path/to/hippunfold_output /path/to/surfqc --cores 8

For a v1.x run, give either the output folder or its `hippunfold/` subfolder.
The hippunfold folder is only read: the results go to the new folder, which
must be outside it.

## Running it

`hippunfold-surfqc` comes with hippunfold, so run it from the same installation
as `hippunfold`. It needs a version of hippunfold that includes it, but it reads
the outputs of any earlier version, so you do not need the container or
environment the original run used.

With Pixi (see [installation](../getting_started/installation.md)), from the
hippunfold folder:

```bash
pixi run hippunfold-surfqc /path/to/hippunfold_output /path/to/surfqc --cores 8
```

With Apptainer (or Singularity), using the hippunfold container: bind the folder
holding the hippunfold outputs and the one for the results, and run
`hippunfold-surfqc` instead of `hippunfold`:

```bash
apptainer pull hippunfold_{{ current_tag }}.sif docker://khanlab/hippunfold:{{ current_tag }}

apptainer run -e \
  --bind /path/to/data:/data \
  hippunfold_{{ current_tag }}.sif \
  hippunfold-surfqc /data/hippunfold_output /data/surfqc --cores 8
```

With Docker:

```bash
docker run -it --rm \
  -v /path/to/data:/data \
  khanlab/hippunfold:{{ current_tag }} \
  hippunfold-surfqc /data/hippunfold_output /data/surfqc --cores 8
```

It needs no GPU and little memory, and took under a minute for three subjects
with `--cores 6`, so it can run on a desktop machine. With many subjects,
give it more cores; the group viewer holds every subject's surfaces, so it
grows with the number of subjects.

It finds each subject (and session), hemisphere and label, and their final
surfaces, then writes:

    surfqc/
    ├── dataset_description.json
    ├── group_den-8k_desc-surface_qc.html          # group summary
    ├── group_den-8k_desc-surface_qcmetrics.tsv    # metrics, one row per surface
    ├── group_den-8k_desc-surface_qcchecks.tsv     # every check of every surface
    ├── group_den-8k_desc-surfaces_viewer.html     # all subjects' surfaces
    └── sub-001
        ├── metric
        │   └── sub-001_hemi-L_den-8k_label-hipp_gyrification.shape.gii   # if missing from the run
        └── qc
            ├── sub-001_den-8k_desc-surface_qc.html
            ├── sub-001_den-8k_desc-surface_qcchecks.tsv
            ├── sub-001_den-8k_desc-surfaces_viewer.html
            └── sub-001_hemi-L_den-8k_label-hipp_desc-surface_qcmetrics.json

- **Subject report** (`desc-surface_qc.html`): the topology and mesh quality
  checks of each surface, as described in [QC](../outputs/QC.md), with every
  defect listed and located on the surface.
- **Group summary** (`group_*_desc-surface_qc.html`): how many surfaces fail
  each check, the main metrics of every surface across subjects (hover for
  details, click to open the subject's report), and a table of every surface,
  worst first. Values far from the rest of the group for the same label
  (beyond 3 IQR from the quartiles) are marked as outliers.
- **Surface viewers** (`desc-surfaces_viewer.html`): each surface in anatomical
  and unfolded space, coloured by its metrics and subfields.

## Which surfaces are checked

Older runs keep only the surfaces resampled to the output densities (e.g.
`8k` for v2, `0p5mm` for v1), not the native mesh that the pipeline's own
surface QC checks. By default one density is checked: `native` if it was
written, otherwise `8k` or `0p5mm`; choose others with `--density` (or
`--density all`). The surfaces are taken in `corobl`, `T1w` or `T2w` space,
whichever was written (or `--space`).

Results on resampled surfaces are not comparable with those of the pipeline on
the native mesh. Mapping the template mesh into each subject adds sliver
triangles and, in tight folds, self-intersections, and the template mesh has a
few interior edges joining two boundary vertices. The unfolded mapping is
checked using the Laplace coordinates if the run wrote them at that density
(v2), otherwise the subject's unfolded (`space-unfold`) surface (v1). On these
resampled meshes, folds in the mapping can show up as self-intersections as
well as flipped faces.
Use the reports to compare subjects with each other.

The source/sink report and the comparison of intermediate processing stages
need files that are not kept, so they are not made.

## Gyrification

Since v2.4, `gyrification` is the smoothing-based gyrification index, and the
earlier measure (the ratio of native to unfolded surface area) is called
`legacygyrification`. For runs before v2.4, the run's `gyrification` is shown
as `legacygyrification`. The smoothing-based index is computed on the checked
midthickness and written to `metric/`. It uses the default scale and pooling
(1.5 mm) and the same soft normalization as the pipeline. Because the pipeline
computes it on the native mesh, values differ from those of a v2.4 run. For
one test subject, the values on the `8k` surfaces correlated with the pipeline's
at r ≈ 0.85 for hipp (medians within 1%), and r ≈ 0.7 for the dentate, whose
mesh is coarse at this density. If the run has no gyrification at all, `legacygyrification` is computed
from the unfolded surface. Use `--no-gyrification` to skip this.

## Command-line interface

```{argparse}
---
filename: ../hippunfold/surfqc.py
func: gen_parser
prog: hippunfold-surfqc
---
```
