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

This module holds only the command line (standard library only, so the docs
can render its help); the implementation is in workflow/lib/surfqc.py.
"""

import logging
import sys
from argparse import ArgumentParser
from pathlib import Path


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


def main(argv=None):
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s"
    )
    args = gen_parser().parse_args(argv)
    # the workflow's lib/ is imported as `lib`, as by the workflow scripts
    workflow_dir = str(Path(__file__).resolve().parent / "workflow")
    if workflow_dir not in sys.path:
        sys.path.insert(0, workflow_dir)
    from lib.surfqc import run

    sys.exit(run(args))


if __name__ == "__main__":
    main()
