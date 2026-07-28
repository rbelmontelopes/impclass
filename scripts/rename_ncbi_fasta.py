#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Jul 27 11:08:29 2026

@author: ricardo
"""

#!/usr/bin/env python3

import argparse
import json
import re
import shutil
from pathlib import Path
import pathlib


def sanitize_name(name):
    """
    Convert an NCBI organism name into a filesystem-safe identifier.
    """

    # Keep only genus + species
    parts = name.split()
    short = "_".join(parts) #short = "_".join(parts[:2])

    # Remove brackets and parentheses
    short = re.sub(r"[\[\]\(\)]", "", short)

    # Replace punctuation with underscores
    short = re.sub(r"[.,;:/\\'\"`]", "_", short)

    # Replace whitespace with underscores
    short = re.sub(r"\s+", "_", short)

    # Remove any remaining unsafe characters
    short = re.sub(r"[^A-Za-z0-9_-]", "_", short)

    # Collapse repeated underscores
    short = re.sub(r"_+", "_", short)

    return short.strip("_")


def load_mapping(report_file, prefix):
    mapping = {}

    with open(report_file) as f:
        for line in f:
            if not line.strip():
                continue

            rec = json.loads(line)

            acc = rec["accession"]
            org = rec["organism"]["organismName"]

            safe = sanitize_name(org)

            if prefix:
                final = f"{prefix}_{safe}_{acc}"
            else:
                final = f"{safe}_{acc}"

            mapping[acc] = (org, final)

    return mapping


def accession_from_filename(filename):
    """
    Extract GCA/GCF accession from NCBI FASTA filename.
    """

    m = re.search(r"(GC[AF]_\d{9}\.\d{1})", filename)

    if m:
        return m.group(1)

    raise RuntimeError(f"Cannot determine accession from {filename}")


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--report", required=False)
    #parser.add_argument("--indir", required=True)
    parser.add_argument("--outdir", required=True)

    parser.add_argument(
        "--prefix",
        choices=["REF", "ID", ""],
        default=""
    )

    parser.add_argument(
        "--mapping",
        default="mapping.tsv"
    )

    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(exist_ok=True)
    indir=pathlib.Path().resolve()
    if args.prefix == "REF":

        mapping = load_mapping(args.report, args.prefix)

        with open(args.mapping, "w") as fout:

            fout.write("accession\toriginal_name\tsanitized_name\n")

            for acc in sorted(mapping):

                org, safe = mapping[acc]

                fout.write(f"{acc}\t{org}\t{safe}\n")
        #indir=pathlib.Path().resolve()       

        for fasta in Path(indir).glob("*.fna"):

            if fasta.is_dir():
                continue

            acc = accession_from_filename(fasta.name)

            if acc not in mapping:
                print(f"WARNING: {acc} not present in report")
                continue

            _, safe = mapping[acc]

            shutil.copy2(fasta, f"{outdir}/{safe}.fna")
            
    if args.prefix == "ID":
        for fasta in Path(indir).glob("*.fna"):

            if fasta.is_dir():
                continue

            filaname = Path(fasta).stem

            safe=sanitize_name(filaname)

            shutil.copy2(fasta, f"{outdir}/ID_{safe}.fna")


if __name__ == "__main__":
    main()