#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import statistics
from collections import defaultdict
from urllib.parse import unquote


TRANSCRIPT_TYPES = {
    "mRNA", "transcript", "lnc_RNA", "tRNA", "rRNA",
    "snRNA", "snoRNA", "miRNA", "ncRNA", "pseudogenic_transcript"
}


def parse_attr(attr_str):
    attrs = {}
    for item in attr_str.strip().split(";"):
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k] = unquote(v)
        elif " " in item:
            k, v = item.split(" ", 1)
            attrs[k] = unquote(v.strip('"'))
    return attrs


def split_parent(parent_value):
    if not parent_value:
        return []
    return [x.strip() for x in parent_value.split(",") if x.strip()]


def merge_intervals(intervals):
    if not intervals:
        return []

    intervals = sorted(intervals, key=lambda x: (x[0], x[1]))
    merged = [list(intervals[0])]

    for s, e in intervals[1:]:
        if s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])

    return [(s, e) for s, e in merged]


def interval_total_length(intervals):
    return sum(e - s + 1 for s, e in intervals)


def mean_or_na(values):
    if not values:
        return "NA"
    return statistics.mean(values)


def median_or_na(values):
    if not values:
        return "NA"
    return statistics.median(values)


def fmt(x):
    if x == "NA":
        return "NA"
    if isinstance(x, int):
        return str(x)
    return f"{x:.2f}"


def parse_fasta_lengths(fasta_file):
    lengths = {}
    if not fasta_file:
        return lengths

    current_id = None
    current_len = 0

    with open(fasta_file, "r") as f:
        for line in f:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    lengths[current_id] = current_len

                header = line[1:].strip()
                current_id = header.split()[0]
                current_len = 0
            else:
                current_len += len(line.strip())

        if current_id is not None:
            lengths[current_id] = current_len

    return lengths


def main():
    parser = argparse.ArgumentParser(
        description="Calculate gene structure statistics from final GFF3 annotation."
    )
    parser.add_argument(
        "-g", "--gff3",
        required=True,
        help="Final GFF3 file, e.g. Paragonimus_proliferus.gff3"
    )
    parser.add_argument(
        "--cds",
        default=None,
        help="Optional CDS fasta file for sanity check"
    )
    parser.add_argument(
        "--pep",
        default=None,
        help="Optional protein fasta file for sanity check"
    )
    parser.add_argument(
        "-o", "--out",
        default="gene_structure_statistics.tsv",
        help="Output TSV file"
    )
    args = parser.parse_args()

    genes = {}
    transcripts = {}
    gene_to_transcripts = defaultdict(list)
    transcript_exons = defaultdict(list)
    transcript_cds = defaultdict(list)

    # -----------------------------
    # 1. Parse GFF3
    # -----------------------------
    with open(args.gff3, "r") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue

            parts = line.rstrip("\n").split("\t")
            if len(parts) != 9:
                continue

            seqid, source, feature, start, end, score, strand, phase, attr_str = parts
            start = int(start)
            end = int(end)
            attrs = parse_attr(attr_str)

            feature_lower = feature.lower()

            if feature_lower == "gene":
                gid = attrs.get("ID") or attrs.get("gene_id") or attrs.get("Name")
                if gid:
                    genes[gid] = {
                        "seqid": seqid,
                        "start": start,
                        "end": end,
                        "strand": strand
                    }

            elif feature in TRANSCRIPT_TYPES or feature_lower in {"mrna", "transcript"}:
                tid = attrs.get("ID") or attrs.get("transcript_id") or attrs.get("Name")
                parents = split_parent(attrs.get("Parent")) or [attrs.get("gene_id")]
                gid = parents[0] if parents and parents[0] else tid

                if tid:
                    transcripts[tid] = {
                        "gene_id": gid,
                        "seqid": seqid,
                        "start": start,
                        "end": end,
                        "strand": strand
                    }
                    gene_to_transcripts[gid].append(tid)

            elif feature_lower == "exon":
                parents = split_parent(attrs.get("Parent"))
                if not parents:
                    parents = [attrs.get("transcript_id") or attrs.get("gene_id")]

                for tid in parents:
                    if not tid:
                        continue
                    transcript_exons[tid].append((start, end))

                    # Some GFF3 files use gene ID directly as Parent for exon.
                    # If this parent has not appeared as transcript, create a pseudo transcript.
                    if tid not in transcripts:
                        transcripts[tid] = {
                            "gene_id": tid,
                            "seqid": seqid,
                            "start": start,
                            "end": end,
                            "strand": strand
                        }
                        gene_to_transcripts[tid].append(tid)

            elif feature_lower == "cds":
                parents = split_parent(attrs.get("Parent"))
                if not parents:
                    parents = [attrs.get("transcript_id") or attrs.get("gene_id")]

                for tid in parents:
                    if not tid:
                        continue
                    transcript_cds[tid].append((start, end))

                    if tid not in transcripts:
                        transcripts[tid] = {
                            "gene_id": tid,
                            "seqid": seqid,
                            "start": start,
                            "end": end,
                            "strand": strand
                        }
                        gene_to_transcripts[tid].append(tid)

    # -----------------------------
    # 2. Infer missing gene intervals
    # -----------------------------
    for tid, tinfo in transcripts.items():
        gid = tinfo["gene_id"]

        all_regions = []
        all_regions.extend(transcript_exons.get(tid, []))
        all_regions.extend(transcript_cds.get(tid, []))
        all_regions.append((tinfo["start"], tinfo["end"]))

        min_start = min(x[0] for x in all_regions)
        max_end = max(x[1] for x in all_regions)

        if gid not in genes:
            genes[gid] = {
                "seqid": tinfo["seqid"],
                "start": min_start,
                "end": max_end,
                "strand": tinfo["strand"]
            }
        else:
            genes[gid]["start"] = min(genes[gid]["start"], min_start)
            genes[gid]["end"] = max(genes[gid]["end"], max_end)

    # -----------------------------
    # 3. Choose representative transcript for each gene
    #    Rule: longest CDS, then longest exon span
    # -----------------------------
    representative = {}

    for gid, tids in gene_to_transcripts.items():
        best_tid = None
        best_key = None

        for tid in tids:
            exons = merge_intervals(transcript_exons.get(tid, []))
            cds = merge_intervals(transcript_cds.get(tid, []))

            # If exon features are absent, use CDS blocks as fallback for exon/intron statistics.
            exon_like = exons if exons else cds

            cds_len = interval_total_length(cds)
            exon_span_len = interval_total_length(exon_like)
            exon_count = len(exon_like)

            key = (cds_len, exon_span_len, exon_count)

            if best_key is None or key > best_key:
                best_key = key
                best_tid = tid

        if best_tid:
            representative[gid] = best_tid

    # -----------------------------
    # 4. Calculate requested statistics
    # -----------------------------
    gene_spans = []
    exon_counts_per_gene = []
    exon_lengths = []
    cds_lengths_per_gene = []
    intron_lengths = []

    for gid, ginfo in genes.items():
        gene_spans.append(ginfo["end"] - ginfo["start"] + 1)

        tid = representative.get(gid)
        if not tid:
            continue

        exons = merge_intervals(transcript_exons.get(tid, []))
        cds = merge_intervals(transcript_cds.get(tid, []))

        # Fallback: if no exon features, use CDS blocks as exon-like structures.
        exon_like = exons if exons else cds

        exon_counts_per_gene.append(len(exon_like))

        for s, e in exon_like:
            exon_lengths.append(e - s + 1)

        cds_lengths_per_gene.append(interval_total_length(cds))

        exon_like_sorted = sorted(exon_like, key=lambda x: x[0])
        for i in range(len(exon_like_sorted) - 1):
            intron_len = exon_like_sorted[i + 1][0] - exon_like_sorted[i][1] - 1
            if intron_len > 0:
                intron_lengths.append(intron_len)

    # -----------------------------
    # 5. Intergenic length
    #    Positive gaps between adjacent gene intervals on the same sequence.
    # -----------------------------
    genes_by_seqid = defaultdict(list)

    for gid, ginfo in genes.items():
        genes_by_seqid[ginfo["seqid"]].append((ginfo["start"], ginfo["end"], gid))

    intergenic_lengths = []

    for seqid, intervals in genes_by_seqid.items():
        intervals = sorted(intervals, key=lambda x: (x[0], x[1]))

        if not intervals:
            continue

        current_start, current_end, current_gid = intervals[0]

        for s, e, gid in intervals[1:]:
            gap = s - current_end - 1
            if gap > 0:
                intergenic_lengths.append(gap)

            current_end = max(current_end, e)

    # -----------------------------
    # 6. Optional FASTA sanity check
    # -----------------------------
    cds_fasta_lengths = parse_fasta_lengths(args.cds)
    pep_fasta_lengths = parse_fasta_lengths(args.pep)

    results = [
        ("Number of Genes", len(genes), "count"),
        ("Mean Gene Genomic Span", mean_or_na(gene_spans), "bp"),
        ("Mean Exon Count", mean_or_na(exon_counts_per_gene), "count"),
        ("Median Exon Count", median_or_na(exon_counts_per_gene), "count"),
        ("Mean Exon Length", mean_or_na(exon_lengths), "bp"),
        ("Median Exon Length", median_or_na(exon_lengths), "bp"),
        ("Mean CDS Length", mean_or_na(cds_lengths_per_gene), "bp"),
        ("Median CDS Length", median_or_na(cds_lengths_per_gene), "bp"),
        ("Mean Intron Length", mean_or_na(intron_lengths), "bp"),
        ("Median Intron Length", median_or_na(intron_lengths), "bp"),
        ("Mean Intergenic Length", mean_or_na(intergenic_lengths), "bp"),
        ("Median Intergenic Length", median_or_na(intergenic_lengths), "bp"),
    ]

    with open(args.out, "w") as out:
        out.write("Metric\tValue\tUnit\n")
        for metric, value, unit in results:
            out.write(f"{metric}\t{fmt(value)}\t{unit}\n")

    print("\nGene structure statistics")
    print("=" * 60)
    for metric, value, unit in results:
        print(f"{metric:35s}\t{fmt(value)}\t{unit}")

    print("\nSanity check")
    print("=" * 60)
    print(f"Genes counted from GFF3:              {len(genes)}")
    print(f"Representative transcripts counted:  {len(representative)}")
    print(f"Transcripts parsed from GFF3:         {len(transcripts)}")
    print(f"Exon records parsed from GFF3:        {sum(len(v) for v in transcript_exons.values())}")
    print(f"CDS records parsed from GFF3:         {sum(len(v) for v in transcript_cds.values())}")

    if cds_fasta_lengths:
        print(f"CDS sequences in FASTA:               {len(cds_fasta_lengths)}")
        print(f"Mean CDS FASTA length:                {fmt(statistics.mean(cds_fasta_lengths.values()))} bp")
        print(f"Median CDS FASTA length:              {fmt(statistics.median(cds_fasta_lengths.values()))} bp")

    if pep_fasta_lengths:
        print(f"Protein sequences in FASTA:           {len(pep_fasta_lengths)}")
        print(f"Mean protein length:                  {fmt(statistics.mean(pep_fasta_lengths.values()))} aa")
        print(f"Median protein length:                {fmt(statistics.median(pep_fasta_lengths.values()))} aa")

    print(f"\nOutput written to: {args.out}")


if __name__ == "__main__":
    main()

