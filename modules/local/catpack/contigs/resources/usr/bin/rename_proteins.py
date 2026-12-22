#!/usr/bin/env python

"""
This script renames the genes from metaeuk prediction so that they match
contig names, which is necessary for cat, and then concatenates the
prokariotic and eukaritic genes.
"""

import argparse
import gzip
import shutil
from pathlib import Path


def rename_proteins(outname, prokaryotic_prots, eukaryotic_prots=None):
    outpath = f"{outname}_all.fasta.gz"
    if eukaryotic_prots is None:
        Path(outpath).symlink_to(prokaryotic_prots)
        return
    shutil.copy(prokaryotic_prots, outpath)
    with gzip.open(outpath, "at") as outfile, gzip.open(eukaryotic_prots, "rt") as hdle:
        for line in hdle:
            if line.startswith(">"):
                gene, contig, _ = line.split("|", 2)
                outfile.write(f">{contig}_{gene.lstrip('>')}\n")
            else:
                outfile.write(line)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("outname", help="prefix for output file.", type=str)
    parser.add_argument(
        "prokaryotic_prots", help="path to prokaryotic proteins file.", type=Path
    )
    parser.add_argument(
        "eukaryotic_prots",
        help="path to eukaryotic proteins file.",
        type=Path,
        nargs="?",
    )
    args = parser.parse_args()
    rename_proteins(args.outname, args.prokaryotic_prots, args.eukaryotic_prots)
