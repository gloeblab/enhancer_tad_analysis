#!/usr/bin/env python3
"""
02_enhancer_tad_overlap.py — Assess whether CRISPRi enhancer-target pairs
fall within the same TAD.

Reads:
  - CRISPRi enhancer-target pairs (DESeq2 results)
  - Arrowhead TAD calls (from 01_call_tads.sh)

Outputs:
  - Annotated enhancer-target table with TAD membership
  - Summary statistics
  - Visualization plots

Usage:
    python 02_enhancer_tad_overlap.py \
        --crispr CKD_1012_DESeq2_final_results.txt \
        --tads /mnt/scratch/user/gloeb/YA15371/tad_calls/combined_10000bp/10000_blocks.bedpe \
        --output results/
"""

import argparse
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path


def load_crispr_data(filepath):
    """Load CRISPRi enhancer-target pairs."""
    df = pd.read_csv(filepath, sep='\t')

    # Extract key columns
    pairs = df[['target', 'gene_hit', 'target_chr', 'target_start',
                 'hit_chr', 'gene_tss_cord', 'gene_tss_hit_distance_to_target',
                 'lfcShrink_avg_log2FC', 'p_val_adj_GW_screenwide',
                 'screenwide_hit_check', 'window_hit_check',
                 'hit_protein_coding_check', 'type']].copy()

    pairs.columns = ['enhancer_id', 'gene', 'enh_chr', 'enh_pos',
                      'gene_chr', 'tss_pos', 'distance',
                      'log2fc', 'padj_screenwide',
                      'screenwide_hit', 'window_hit',
                      'protein_coding', 'element_type']

    # Ensure positions are numeric
    pairs['enh_pos'] = pd.to_numeric(pairs['enh_pos'], errors='coerce')
    pairs['tss_pos'] = pd.to_numeric(pairs['tss_pos'], errors='coerce')
    pairs['distance'] = pd.to_numeric(pairs['distance'], errors='coerce')

    return pairs


def load_tads(filepath):
    """Load Arrowhead TAD calls from BEDPE format.

    Arrowhead outputs: chr1 x1 x2 chr2 y1 y2 color score uVarScore lVarScore upSign loSign
    TADs are on the diagonal, so chr1==chr2 and the TAD spans x1-y2.
    """
    tads = pd.read_csv(filepath, sep='\t', comment='#',
                       header=None, names=[
                           'chr1', 'x1', 'x2', 'chr2', 'y1', 'y2',
                           'color', 'score', 'uVarScore', 'lVarScore',
                           'upSign', 'loSign'
                       ])

    # TAD boundaries: chromosome, start (x1), end (y2)
    tad_bed = pd.DataFrame({
        'chr': tads['chr1'],
        'start': tads['x1'],
        'end': tads['y2']
    })

    # Add size
    tad_bed['size'] = tad_bed['end'] - tad_bed['start']

    return tad_bed


def find_tad_for_position(chrom, pos, tads):
    """Find which TAD(s) a genomic position falls within.

    Returns list of TAD indices. A position can be in multiple TADs
    (nested TADs).
    """
    mask = (tads['chr'] == chrom) & (tads['start'] <= pos) & (tads['end'] >= pos)
    return tads[mask].index.tolist()


def annotate_pairs_with_tads(pairs, tads):
    """For each enhancer-target pair, determine if both fall in the same TAD."""

    results = []
    for _, row in pairs.iterrows():
        enh_tads = set(find_tad_for_position(row['enh_chr'], row['enh_pos'], tads))
        tss_tads = set(find_tad_for_position(row['gene_chr'], row['tss_pos'], tads))

        # Check if enhancer and TSS share any TAD
        shared_tads = enh_tads & tss_tads
        same_tad = len(shared_tads) > 0

        # Check if on same chromosome (trans pairs can't be in same TAD)
        same_chr = row['enh_chr'] == row['gene_chr']

        # Get the smallest shared TAD (most specific)
        smallest_shared_tad_size = None
        if shared_tads:
            sizes = [tads.loc[i, 'size'] for i in shared_tads]
            smallest_shared_tad_size = min(sizes)

        results.append({
            'enhancer_id': row['enhancer_id'],
            'gene': row['gene'],
            'enh_chr': row['enh_chr'],
            'enh_pos': row['enh_pos'],
            'gene_chr': row['gene_chr'],
            'tss_pos': row['tss_pos'],
            'distance': row['distance'],
            'log2fc': row['log2fc'],
            'padj_screenwide': row['padj_screenwide'],
            'screenwide_hit': row['screenwide_hit'],
            'window_hit': row['window_hit'],
            'protein_coding': row['protein_coding'],
            'same_chr': same_chr,
            'enh_in_tad': len(enh_tads) > 0,
            'tss_in_tad': len(tss_tads) > 0,
            'same_tad': same_tad,
            'n_shared_tads': len(shared_tads),
            'smallest_shared_tad_kb': smallest_shared_tad_size / 1000 if smallest_shared_tad_size else None,
            'n_enh_tads': len(enh_tads),
            'n_tss_tads': len(tss_tads),
        })

    return pd.DataFrame(results)


def print_summary(annotated):
    """Print summary statistics."""
    total = len(annotated)
    same_chr = annotated['same_chr'].sum()
    same_tad = annotated['same_tad'].sum()
    diff_tad = same_chr - same_tad

    print("\n" + "=" * 60)
    print("  ENHANCER-TAD OVERLAP SUMMARY")
    print("=" * 60)
    print(f"\n  Total enhancer-target pairs:     {total}")
    print(f"  Same chromosome:                 {same_chr}")
    print(f"  Same TAD:                        {same_tad} ({100*same_tad/same_chr:.1f}% of cis pairs)")
    print(f"  Different TAD (cis):             {diff_tad} ({100*diff_tad/same_chr:.1f}% of cis pairs)")

    # By significance level
    screen_hits = annotated[annotated['screenwide_hit'] == True]
    if len(screen_hits) > 0:
        sh_same = screen_hits['same_tad'].sum()
        sh_cis = screen_hits['same_chr'].sum()
        print(f"\n  Screenwide hits only (n={len(screen_hits)}):")
        print(f"    Same TAD: {sh_same} ({100*sh_same/sh_cis:.1f}% of cis)")

    # By distance
    print("\n  By enhancer-TSS distance:")
    for label, lo, hi in [("<10 kb", 0, 10000), ("10-50 kb", 10000, 50000),
                           ("50-200 kb", 50000, 200000), ("200-500 kb", 200000, 500000),
                           (">500 kb", 500000, float('inf'))]:
        subset = annotated[(annotated['distance'] >= lo) & (annotated['distance'] < hi) & annotated['same_chr']]
        if len(subset) > 0:
            n_same = subset['same_tad'].sum()
            print(f"    {label:12s}: {n_same}/{len(subset)} same TAD ({100*n_same/len(subset):.0f}%)")

    # Effect size comparison
    same_tad_pairs = annotated[annotated['same_tad'] == True]
    diff_tad_pairs = annotated[(annotated['same_tad'] == False) & (annotated['same_chr'] == True)]
    if len(same_tad_pairs) > 0 and len(diff_tad_pairs) > 0:
        print(f"\n  Mean |log2FC| same TAD:           {same_tad_pairs['log2fc'].abs().mean():.3f}")
        print(f"  Mean |log2FC| different TAD:       {diff_tad_pairs['log2fc'].abs().mean():.3f}")

    print("\n" + "=" * 60)


def plot_results(annotated, output_dir):
    """Generate visualization plots."""

    fig, axes = plt.subplots(2, 2, figsize=(12, 10))

    # 1. Pie chart: same TAD vs different TAD
    ax = axes[0, 0]
    cis = annotated[annotated['same_chr']]
    same = cis['same_tad'].sum()
    diff = len(cis) - same
    ax.pie([same, diff], labels=[f'Same TAD\n(n={same})', f'Different TAD\n(n={diff})'],
           colors=['#2ecc71', '#e74c3c'], autopct='%1.1f%%', startangle=90)
    ax.set_title('Enhancer-Target TAD Co-localization')

    # 2. Distance vs same TAD
    ax = axes[0, 1]
    cis_same = cis[cis['same_tad']]
    cis_diff = cis[~cis['same_tad']]
    if len(cis_same) > 0:
        ax.hist(np.log10(cis_same['distance'].clip(lower=1)), bins=20, alpha=0.6,
                label=f'Same TAD (n={len(cis_same)})', color='#2ecc71')
    if len(cis_diff) > 0:
        ax.hist(np.log10(cis_diff['distance'].clip(lower=1)), bins=20, alpha=0.6,
                label=f'Different TAD (n={len(cis_diff)})', color='#e74c3c')
    ax.set_xlabel('log10(Enhancer-TSS distance, bp)')
    ax.set_ylabel('Count')
    ax.set_title('Distance Distribution by TAD Status')
    ax.legend()

    # 3. Effect size vs same TAD
    ax = axes[1, 0]
    if len(cis_same) > 0:
        ax.scatter(cis_same['distance'] / 1000, cis_same['log2fc'].abs(),
                   c='#2ecc71', alpha=0.6, label='Same TAD', s=40)
    if len(cis_diff) > 0:
        ax.scatter(cis_diff['distance'] / 1000, cis_diff['log2fc'].abs(),
                   c='#e74c3c', alpha=0.6, label='Different TAD', s=40)
    ax.set_xlabel('Enhancer-TSS distance (kb)')
    ax.set_ylabel('|log2 Fold Change|')
    ax.set_title('Effect Size vs Distance')
    ax.legend()

    # 4. Fraction same TAD by distance bin
    ax = axes[1, 1]
    bins = [0, 10000, 25000, 50000, 100000, 200000, 500000, 1000000]
    labels = ['<10k', '10-25k', '25-50k', '50-100k', '100-200k', '200-500k', '>500k']
    cis_binned = cis.copy()
    cis_binned['dist_bin'] = pd.cut(cis_binned['distance'], bins=bins, labels=labels[:len(bins)-1])
    frac = cis_binned.groupby('dist_bin', observed=True)['same_tad'].agg(['sum', 'count'])
    frac['fraction'] = frac['sum'] / frac['count']
    frac = frac[frac['count'] >= 1]
    ax.bar(range(len(frac)), frac['fraction'], color='#3498db')
    ax.set_xticks(range(len(frac)))
    ax.set_xticklabels(frac.index, rotation=45, ha='right')
    ax.set_ylabel('Fraction in Same TAD')
    ax.set_xlabel('Enhancer-TSS Distance')
    ax.set_title('TAD Co-localization Rate by Distance')
    ax.set_ylim(0, 1.05)
    # Add counts above bars
    for i, (_, row) in enumerate(frac.iterrows()):
        ax.text(i, row['fraction'] + 0.02, f"n={int(row['count'])}", ha='center', fontsize=8)

    plt.tight_layout()
    plt.savefig(output_dir / 'enhancer_tad_overlap.png', dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Plot saved: {output_dir / 'enhancer_tad_overlap.png'}")


def main():
    parser = argparse.ArgumentParser(description='Enhancer-TAD overlap analysis')
    parser.add_argument('--crispr', required=True, help='CRISPRi DESeq2 results file')
    parser.add_argument('--tads', required=True, help='Arrowhead TAD calls (BEDPE format)')
    parser.add_argument('--output', default='results', help='Output directory')
    parser.add_argument('--resolution', default=None, help='Label for TAD resolution used')
    args = parser.parse_args()

    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Load data
    print("Loading CRISPRi data...")
    pairs = load_crispr_data(args.crispr)
    print(f"  {len(pairs)} enhancer-target pairs loaded")

    print("Loading TAD calls...")
    tads = load_tads(args.tads)
    print(f"  {len(tads)} TADs loaded")
    print(f"  Median TAD size: {tads['size'].median()/1000:.0f} kb")
    print(f"  Mean TAD size: {tads['size'].mean()/1000:.0f} kb")

    # Annotate pairs
    print("Annotating enhancer-target pairs with TAD membership...")
    annotated = annotate_pairs_with_tads(pairs, tads)

    # Summary
    print_summary(annotated)

    # Save annotated table
    res_label = f"_{args.resolution}" if args.resolution else ""
    outfile = output_dir / f'enhancer_tad_overlap{res_label}.tsv'
    annotated.to_csv(outfile, sep='\t', index=False)
    print(f"\n  Annotated table saved: {outfile}")

    # Plots
    plot_results(annotated, output_dir)

    # Save cross-TAD pairs for closer inspection
    cross_tad = annotated[(annotated['same_tad'] == False) & (annotated['same_chr'] == True)]
    if len(cross_tad) > 0:
        cross_file = output_dir / f'cross_tad_pairs{res_label}.tsv'
        cross_tad.to_csv(cross_file, sep='\t', index=False)
        print(f"  Cross-TAD pairs saved: {cross_file}")
        print(f"\n  Cross-TAD pairs to investigate:")
        for _, row in cross_tad.iterrows():
            print(f"    {row['enhancer_id']} -> {row['gene']} "
                  f"(dist={row['distance']/1000:.0f}kb, log2FC={row['log2fc']:.2f})")


if __name__ == '__main__':
    main()
