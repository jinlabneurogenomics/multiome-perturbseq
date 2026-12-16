#!/usr/bin/env python3
"""
One-time: split the merged BD Rhapsody fragments file into per-(sample.tag)
files so each pycisTopic `create_cistopic_object_from_fragments` call reads
only its own data (~1/15 the size).

Inputs:
  - scplus_input/singlet_barcodes/<tag>.tsv     (one per sample.tag)
  - scplus_input/fragments_paths.tsv            (tag -> merged fragments path)

Outputs:
  - scplus_input/fragments_per_tag/<tag>.bed.gz (bgzipped + tabix-indexed)
  - scplus_input/fragments_paths.tsv            (rewritten to point at the new files)

Streaming single-pass over the merged file. Memory bounded by the barcode->tag
hash map (~few MB) plus 15 open output buffers.
"""

import os
import gzip
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

WORK_DIR    = Path(os.environ.get("GRN_WORK_DIR", "/path/to/work"))
INPUT_DIR   = WORK_DIR / "scplus_input"
SINGLET_DIR = INPUT_DIR / "singlet_barcodes"
FRAG_PATHS  = INPUT_DIR / "fragments_paths.tsv"
OUT_DIR     = INPUT_DIR / "fragments_per_tag"
OUT_DIR.mkdir(exist_ok=True)


def main():
    # 1. Identify the merged source file (all tags currently point at the same one)
    frag_df = pd.read_csv(FRAG_PATHS, sep="\t")
    src_paths = frag_df["fragments"].unique()
    if len(src_paths) != 1:
        sys.exit(f"Expected one merged source; got {len(src_paths)}: {src_paths}")
    src = Path(src_paths[0])
    if not src.exists():
        sys.exit(f"Source fragments file missing: {src}")
    print(f"Source: {src}")

    # 2. Build barcode -> tag map from singlet lists
    bc_to_tag = {}
    for f in sorted(SINGLET_DIR.glob("*.tsv")):
        tag = f.stem
        for bc in f.read_text().splitlines():
            bc = bc.strip()
            if bc:
                bc_to_tag[bc] = tag
    tags = sorted(set(bc_to_tag.values()))
    print(f"Mapped {len(bc_to_tag)} barcodes -> {len(tags)} tags")

    # Sanity-check against fragments_paths.tsv
    tags_from_paths = set(frag_df["sample.tag"])
    if set(tags) != tags_from_paths:
        missing = tags_from_paths - set(tags)
        extra   = set(tags) - tags_from_paths
        sys.exit(f"Tag mismatch. Missing from singlets: {missing}; extra: {extra}")

    # 3. Open one plain-text output per tag; bgzip after.
    tmp_paths = {t: OUT_DIR / f"{t}.bed" for t in tags}
    out_fhs   = {t: open(p, "w") for t, p in tmp_paths.items()}

    n_total = n_kept = 0
    try:
        opener = gzip.open if str(src).endswith(".gz") else open
        with opener(src, "rt") as fh:
            for line in fh:
                n_total += 1
                # fragments format: chr\tstart\tend\tbarcode\tcount
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 4:
                    continue
                tag = bc_to_tag.get(cols[3])
                if tag is not None:
                    out_fhs[tag].write(line)
                    n_kept += 1
                if n_total % 50_000_000 == 0:
                    print(f"  processed {n_total/1e6:.0f}M rows, kept {n_kept/1e6:.1f}M")
    finally:
        for fh in out_fhs.values():
            fh.close()

    print(f"Total: {n_total/1e6:.1f}M rows; kept {n_kept/1e6:.1f}M ({100*n_kept/n_total:.1f}%)")

    # 4. bgzip + tabix each per-tag file
    for t in tags:
        bed = tmp_paths[t]
        gz  = OUT_DIR / f"{t}.bed.gz"
        if gz.exists():
            gz.unlink()
        if (OUT_DIR / f"{t}.bed.gz.tbi").exists():
            (OUT_DIR / f"{t}.bed.gz.tbi").unlink()
        print(f"  bgzip+tabix: {t}")
        subprocess.run(["bgzip", "-f", str(bed)], check=True)
        subprocess.run(["tabix", "-p", "bed", str(gz)], check=True)

    # 5. Rewrite fragments_paths.tsv to point at the per-tag files
    #    Back up the original first.
    backup = INPUT_DIR / "fragments_paths.merged.bak.tsv"
    if not backup.exists():
        shutil.copy2(FRAG_PATHS, backup)
        print(f"Original fragments_paths.tsv backed up to {backup.name}")

    frag_df["fragments"] = frag_df["sample.tag"].apply(
        lambda t: str(OUT_DIR / f"{t}.bed.gz"))
    frag_df.to_csv(FRAG_PATHS, sep="\t", index=False)
    print(f"Rewrote {FRAG_PATHS} -> per-tag paths")

    # 6. Quick per-tag size report
    print("\nPer-tag fragment file sizes:")
    for t in tags:
        gz = OUT_DIR / f"{t}.bed.gz"
        size_mb = gz.stat().st_size / 1e6
        print(f"  {t:<20} {size_mb:>8.1f} MB")


if __name__ == "__main__":
    main()

