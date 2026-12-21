#!/usr/bin/env python3
"""
Extracts a target genomic region (e.g. full genome or spike gene) from a
Nextclade full-genome alignment, optionally masks terminal sites, and filters
out sequences that fail minimum coverage or maximum nucleotide divergence
against the NC_019843.3 MERS-CoV reference.

The divergence threshold ensures divergent bat merbecoviruses or synthetic
constructs occasionally uploaded under NCBI taxon 1335626 cannot enter tree
inference even before manual curation.
"""

import argparse
import sys
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


ACGT = frozenset("ACGT")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract target region and QC-filter Nextclade-aligned MERS-CoV sequences."
    )
    parser.add_argument("--alignment", required=True, help="Input Nextclade-aligned FASTA.")
    parser.add_argument("--reference", required=True, help="Reference genome FASTA (same coordinates as alignment).")
    parser.add_argument("--output", required=True, help="Output filtered & sliced alignment FASTA.")
    parser.add_argument("--region-start", type=int, default=0, help="0-based inclusive start coordinate.")
    parser.add_argument("--region-end", type=int, default=None, help="0-based exclusive end coordinate.")
    parser.add_argument("--min-coverage", type=float, default=0.7, help="Minimum fraction of ACGT bases in target region.")
    parser.add_argument("--max-divergence", type=float, default=0.05, help="Maximum nucleotide mismatch rate vs reference.")
    parser.add_argument("--mask-from-beginning", type=int, default=0, help="Number of bases to mask at 5' end of extracted region.")
    parser.add_argument("--mask-from-end", type=int, default=0, help="Number of bases to mask at 3' end of extracted region.")
    return parser.parse_args()


def main():
    args = parse_args()

    ref_rec = SeqIO.read(args.reference, "fasta")
    ref_full = str(ref_rec.seq).upper()
    start = args.region_start
    end = args.region_end if args.region_end is not None else len(ref_full)
    ref_slice = ref_full[start:end]
    region_len = len(ref_slice)

    kept = []
    dropped_cov = []
    dropped_div = []
    total = 0

    for rec in SeqIO.parse(args.alignment, "fasta"):
        total += 1
        seq_slice = str(rec.seq).upper()[start:end]
        if len(seq_slice) != region_len:
            dropped_cov.append((rec.id, 0.0))
            continue

        acgt_sites = 0
        mismatches = 0
        for b_seq, b_ref in zip(seq_slice, ref_slice):
            if b_seq in ACGT:
                acgt_sites += 1
                if b_ref in ACGT and b_seq != b_ref:
                    mismatches += 1

        coverage = acgt_sites / region_len if region_len > 0 else 0.0
        divergence = (mismatches / acgt_sites) if acgt_sites > 0 else 1.0

        if coverage < args.min_coverage:
            dropped_cov.append((rec.id, coverage))
            continue
        if divergence > args.max_divergence:
            dropped_div.append((rec.id, divergence))
            continue

        # Mask terminal positions if configured
        if args.mask_from_beginning > 0 or args.mask_from_end > 0:
            seq_list = list(seq_slice)
            for i in range(min(args.mask_from_beginning, region_len)):
                seq_list[i] = "N"
            for i in range(max(0, region_len - args.mask_from_end), region_len):
                seq_list[i] = "N"
            seq_slice = "".join(seq_list)

        kept.append(SeqRecord(Seq(seq_slice), id=rec.id, name=rec.id, description=""))

    SeqIO.write(kept, args.output, "fasta")

    print(
        f"extract_and_qc_alignment: region={start}..{end} ({region_len} bp) | "
        f"total={total}, kept={len(kept)}, "
        f"dropped_low_coverage(<{args.min_coverage:.2f})={len(dropped_cov)}, "
        f"dropped_high_divergence(>{args.max_divergence:.3f})={len(dropped_div)}",
        file=sys.stderr,
    )
    if dropped_div:
        sample = ", ".join(f"{sid}({div:.3f})" for sid, div in dropped_div[:10])
        print(f"  High-divergence sequences dropped (up to 10): {sample}", file=sys.stderr)
    if len(kept) == 0:
        sys.exit("ERROR: No sequences passed coverage and divergence QC filters.")


if __name__ == "__main__":
    main()
