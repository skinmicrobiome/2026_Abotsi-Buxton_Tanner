#!/usr/bin/env python3
"""
detect_clade_barcode.py

Checks each shotgun metagenomic BAM for evidence of a given clonal group's
presence, using a SNP barcode (positions private + fixed to that clonal
group among the cultured isolates). Works for any clonal group and any
barcode size -- nothing here is specific to CG13 or to 159 sites.

For each BAM and each barcode site, counts reads supporting:
  - the ancestral (reference) allele
  - the clade-variant allele
  - any other base ("other")

Classifies each site per sample as:
  - "variant"   : alt fraction >= MIN_ALT_FRACTION and alt depth >= MIN_ALT_READS,
                  with total depth >= MIN_DEPTH
  - "ancestral" : only/mostly reference allele, depth >= MIN_DEPTH
  - "no_call"   : depth < MIN_DEPTH

Outputs (filenames include the group label so results for different
clonal groups don't collide in the same --outdir):
  1. <outdir>/<group_label>_per_site_calls.tsv     -- one row per (sample, site): full detail
  2. <outdir>/<group_label>_per_sample_summary.tsv -- one row per sample: aggregate call

Usage:
  python3 detect_clade_barcode.py \
      --barcode output/cg12_162_site_barcode.csv \
      --bam-dir /data/abotsire/0_RERUN/Shotgun_data/3044/bam \
      --outdir  /data/abotsire/0_RERUN/Shotgun_data/3044/barcode_results \
      --group-label cg12

  # --group-label is optional -- if omitted, it's inferred from the barcode
  # filename (e.g. "cg12_162_site_barcode.csv" -> "cg12_162_site_barcode")

Requires: pysam (pip install pysam --break-system-packages, or module load on Biowulf)
"""

import argparse
import csv
import glob
import os
import sys

import pysam

# ---- Thresholds (edit here, or expose as CLI args if you want to sweep them) ----
MIN_DEPTH = 10          # minimum total depth at a site to attempt any call
MIN_ALT_READS = 3       # minimum reads supporting the clade-variant allele
MIN_ALT_FRACTION = 0.10 # minimum fraction of reads supporting clade-variant allele
MIN_BASEQ = 17           # minimum base quality (Phred) to count a read's base
MIN_MAPQ = 20             # minimum mapping quality to count a read at all

# Fraction of sites that must be covered at all before a tolerant call is
# attempted, and the concordance required among covered sites to call
# "tolerant positive" -- both apply regardless of how many total sites
# the barcode has.
MIN_COVERED_FRACTION_FOR_TOLERANT_CALL = 0.6
TOLERANT_CONCORDANCE_THRESHOLD = 0.95
# -----------------------------------------------------------------------------


def load_barcode(path):
    """Load a barcode table: site, CHR, POS, ref_allele, clade_variant_allele.

    Works for any number of sites -- the barcode's own row count is what
    downstream code treats as "the total" (n_total_sites), never a
    hardcoded number.
    """
    sites = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            sites.append({
                "site": row["site"],
                "chrom": row["CHR"],
                "pos": int(row["POS"]),  # 1-based, as in core.tab / VCF convention
                "ref_allele": row["ref_allele"].strip().upper(),
                "alt_allele": row["clade_variant_allele"].strip().upper(),
            })
    return sites


def count_bases_at_site(bamfile, chrom, pos_1based):
    """
    Return a dict of base -> read count at the given 1-based genomic position,
    applying MIN_BASEQ and MIN_MAPQ filters. Uses pysam's pileup (0-based internally).
    """
    counts = {}
    pos_0based = pos_1based - 1

    for pileupcolumn in bamfile.pileup(
        chrom, pos_0based, pos_0based + 1,
        truncate=True,
        min_base_quality=MIN_BASEQ,
        min_mapping_quality=MIN_MAPQ,
        stepper="samtools",
    ):
        if pileupcolumn.pos != pos_0based:
            continue
        for pileupread in pileupcolumn.pileups:
            if pileupread.is_del or pileupread.is_refskip:
                continue
            if pileupread.query_position is None:
                continue
            base = pileupread.alignment.query_sequence[pileupread.query_position]
            base = base.upper()
            counts[base] = counts.get(base, 0) + 1

    return counts


def classify_site(counts, ref_allele, alt_allele):
    """Classify one site's read-count dict into variant/ancestral/no_call, with detail."""
    total_depth = sum(counts.values())
    ref_depth = counts.get(ref_allele, 0)
    alt_depth = counts.get(alt_allele, 0)
    other_depth = total_depth - ref_depth - alt_depth

    if total_depth < MIN_DEPTH:
        call = "no_call"
    else:
        alt_fraction = alt_depth / total_depth if total_depth > 0 else 0.0
        if alt_depth >= MIN_ALT_READS and alt_fraction >= MIN_ALT_FRACTION:
            call = "variant"
        else:
            call = "ancestral"

    return {
        "total_depth": total_depth,
        "ref_depth": ref_depth,
        "alt_depth": alt_depth,
        "other_depth": other_depth,
        "alt_fraction": round(alt_depth / total_depth, 4) if total_depth > 0 else None,
        "call": call,
    }


def process_sample(bam_path, barcode_sites):
    """Run all barcode sites against one BAM. Returns list of per-site result dicts."""
    sample = os.path.basename(bam_path).replace(".sorted.bam", "")
    results = []

    with pysam.AlignmentFile(bam_path, "rb") as bamfile:
        for site in barcode_sites:
            counts = count_bases_at_site(bamfile, site["chrom"], site["pos"])
            cls = classify_site(counts, site["ref_allele"], site["alt_allele"])

            results.append({
                "sample": sample,
                "site": site["site"],
                "chrom": site["chrom"],
                "pos": site["pos"],
                "ref_allele": site["ref_allele"],
                "alt_allele": site["alt_allele"],
                **cls,
            })

    return results


def summarize_sample(sample, per_site_results, n_total_sites):
    """Aggregate one sample's per-site calls into a single summary row.

    n_total_sites comes from len(barcode_sites) at call time -- every
    threshold below is computed relative to it, not to any fixed number.
    """
    n_variant = sum(1 for r in per_site_results if r["call"] == "variant")
    n_ancestral = sum(1 for r in per_site_results if r["call"] == "ancestral")
    n_no_call = sum(1 for r in per_site_results if r["call"] == "no_call")
    n_covered = n_variant + n_ancestral  # sites with a real call (not no_call)

    strict_pass = (n_variant == n_total_sites)

    # Tolerant/coverage-aware call: require a minimum number of covered sites,
    # and a high concordance rate among those that ARE covered.
    min_covered_for_tolerant_call = int(MIN_COVERED_FRACTION_FOR_TOLERANT_CALL * n_total_sites)

    if n_covered >= min_covered_for_tolerant_call:
        concordance = n_variant / n_covered if n_covered > 0 else 0.0
        tolerant_pass = concordance >= TOLERANT_CONCORDANCE_THRESHOLD
    else:
        concordance = None
        tolerant_pass = False  # insufficient coverage to make any confident call

    return {
        "sample": sample,
        "n_sites_total": n_total_sites,
        "n_sites_covered": n_covered,
        "n_sites_variant": n_variant,
        "n_sites_ancestral": n_ancestral,
        "n_sites_no_call": n_no_call,
        "pct_covered": round(100 * n_covered / n_total_sites, 1),
        "concordance_among_covered": round(concordance, 4) if concordance is not None else "NA",
        "strict_all_sites_pass": strict_pass,
        "tolerant_call_pass": tolerant_pass,
    }


def infer_group_label(barcode_path):
    """Default group label = barcode filename without its extension.

    e.g. "cg12_162_site_barcode.csv" -> "cg12_162_site_barcode"
    Used only when --group-label isn't supplied, so outputs stay tied to
    the barcode that produced them without requiring the user to repeat
    the name on the command line.
    """
    return os.path.splitext(os.path.basename(barcode_path))[0]


def main():
    parser = argparse.ArgumentParser(
        description="Detect a clonal group's SNP clade barcode in shotgun BAMs "
                     "(works for any clonal group / any barcode size)"
    )
    parser.add_argument("--barcode", required=True,
                         help="Path to the barcode CSV (site, CHR, POS, ref_allele, clade_variant_allele)")
    parser.add_argument("--bam-dir", required=True, help="Directory containing *.sorted.bam files")
    parser.add_argument("--outdir", required=True, help="Output directory for results")
    parser.add_argument("--group-label", default=None,
                         help="Label used in output filenames (e.g. 'cg12'). "
                              "Defaults to the barcode filename if omitted.")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    group_label = args.group_label or infer_group_label(args.barcode)

    barcode_sites = load_barcode(args.barcode)
    n_total_sites = len(barcode_sites)
    print(f"Loaded {n_total_sites} barcode sites from {args.barcode} (group: {group_label})", file=sys.stderr)

    bam_paths = sorted(glob.glob(os.path.join(args.bam_dir, "*.sorted.bam")))
    print(f"Found {len(bam_paths)} BAM files in {args.bam_dir}", file=sys.stderr)

    if len(bam_paths) == 0:
        print("ERROR: no BAM files found -- check --bam-dir path", file=sys.stderr)
        sys.exit(1)

    all_per_site_rows = []
    all_summary_rows = []

    for i, bam_path in enumerate(bam_paths, 1):
        sample = os.path.basename(bam_path).replace(".sorted.bam", "")
        print(f"[{i}/{len(bam_paths)}] Processing {sample}...", file=sys.stderr)

        per_site_results = process_sample(bam_path, barcode_sites)
        all_per_site_rows.extend(per_site_results)

        summary = summarize_sample(sample, per_site_results, n_total_sites)
        all_summary_rows.append(summary)

    # --- Write per-site detail table ---
    per_site_path = os.path.join(args.outdir, f"{group_label}_per_site_calls.tsv")
    with open(per_site_path, "w", newline="") as f:
        fieldnames = ["sample", "site", "chrom", "pos", "ref_allele", "alt_allele",
                      "total_depth", "ref_depth", "alt_depth", "other_depth",
                      "alt_fraction", "call"]
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(all_per_site_rows)
    print(f"Wrote {per_site_path} ({len(all_per_site_rows)} rows)", file=sys.stderr)

    # --- Write per-sample summary table ---
    summary_path = os.path.join(args.outdir, f"{group_label}_per_sample_summary.tsv")
    with open(summary_path, "w", newline="") as f:
        fieldnames = ["sample", "n_sites_total", "n_sites_covered", "n_sites_variant",
                      "n_sites_ancestral", "n_sites_no_call", "pct_covered",
                      "concordance_among_covered", "strict_all_sites_pass", "tolerant_call_pass"]
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(all_summary_rows)
    print(f"Wrote {summary_path} ({len(all_summary_rows)} rows)", file=sys.stderr)

    n_strict = sum(1 for r in all_summary_rows if r["strict_all_sites_pass"])
    n_tolerant = sum(1 for r in all_summary_rows if r["tolerant_call_pass"])
    print(f"\nDone ({group_label}, {n_total_sites} sites). "
          f"Strict ({n_total_sites}/{n_total_sites}) positive: {n_strict}/{len(all_summary_rows)} samples",
          file=sys.stderr)
    print(f"Tolerant (coverage-aware) positive: {n_tolerant}/{len(all_summary_rows)} samples", file=sys.stderr)


if __name__ == "__main__":
    main()
