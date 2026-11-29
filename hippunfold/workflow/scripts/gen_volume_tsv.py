import re
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd

lookup_df = pd.read_table(snakemake.input.lookup_tsv, index_col="index")

# get indices and names from lookup table
indices = lookup_df.index.to_list()
names = lookup_df.abbreviation.to_list()

# collect output rows
rows = []

for in_img in snakemake.input.segs:
    match = re.search(r"(?:^|_)hemi-([A-Za-z0-9]+)(?:_|$)", Path(in_img).name)
    if match is None:
        raise ValueError(f"Could not parse hemi entity from {in_img}")
    hemi = match.group(1)

    img_nib = nib.load(in_img)
    img = img_nib.get_fdata()
    zooms = img_nib.header.get_zooms()

    # voxel size in mm^3
    voxel_mm3 = np.prod(zooms)

    new_entry = {
        "subject": "sub-{subject}".format(subject=snakemake.wildcards["subject"]),
        "hemi": hemi,
    }

    for index, name in zip(indices, names):
        # add volume as value, name as key
        new_entry[name] = np.sum(img == index) * voxel_mm3

    rows.append(new_entry)

# create dataframe from collected rows
df = pd.DataFrame(rows, columns=["subject", "hemi"] + names)

df.to_csv(snakemake.output.tsv, sep="\t", index=False)
