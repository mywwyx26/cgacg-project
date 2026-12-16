import argparse
import os
import sys
import time
import matplotlib.pyplot as plt
from read_inputs import GENES_DIR, read_files, read_families, read_targetscan
from seed_and_extend import SEED_TYPES, seed_len
import seed_and_extend
import indels
import mutations

OUTPUT_FOLDER = 'main_outputs'

def all_genes():
    # every genes/{gene}.gb, as gene names
    return sorted(f[:-3] for f in os.listdir(GENES_DIR) if f.endswith('.gb'))

def targetscan_file(path, gene):
    # path is one TargetScan results file (only for one gene) or a folder with {gene}.txt for every gene
    if path is None:
        return None
    if os.path.isdir(path):
        file = os.path.join(path, f'{gene}.txt')
        return file if os.path.exists(file) else None
    return path

def mean(values):
    return sum(values) / len(values) if values else None

def mean_change(distances):
    # distances = (reference, mutated), each {name: best distance}, average of mutated - reference over the miRNAs in both
    ref, var = distances
    return mean([var[name] - ref[name] for name in ref.keys() & var.keys()])

def gene_stats(p, t, naive, indel_rows, snp, mutated_indels):
    # one number per metric and seed type for one gene, and the length of the 3' UTR
    stats = {'utr_length': len(t)}
    for kind in SEED_TYPES:
        # a match is a miRNA at one position, so a miRNA that matches twice counts twice
        matches = [(name, locs) for name, offsets in naive[kind].items() for locs in offsets.values()]
        stats[kind] = {
            'seed_matches': len(matches) / len(p),    # per miRNA, so genes with a different number of miRNAs can be compared
            'hamming': mean([len(p[name][1]) - seed_len(kind) - len(locs) for name, locs in matches]),
            'edit_distance': mean([r['distance'] for r in indel_rows[kind]]),
            'hamming_change': mean_change(snp[kind]),
            'edit_distance_change': mean_change(mutated_indels[kind]),
        }
    return stats

# name used for the files, the x label, then the same for every seed type
# seed_matches is not here, it is a scatterplot against the 3' UTR length (output_matches_scatter)
METRICS = (
    ('hamming', 'average hamming distance outside the {kind} seed'),
    ('edit_distance', 'average edit distance outside the {kind} seed (bulges allowed)'),
    ('hamming_change', 'average change in hamming distance after mutation ({kind}, SNP)'),
    ('edit_distance_change', 'average change in edit distance after mutation ({kind}, indels)'),
)

def output_matches_scatter(all_stats, kind):
    # one point per gene: the longer the 3' UTR, the more matches, so a histogram would mostly show the lengths
    # the line is the average over all genes, a gene above it has more matches than its length explains
    # writes main_outputs/seed_matches_{kind}.svg
    genes = list(all_stats)
    lengths = [all_stats[g]['utr_length'] for g in genes]
    matches = [all_stats[g][kind]['seed_matches'] for g in genes]
    slope = sum(matches) / sum(lengths)                      # matches per miRNA per nucleotide of 3' UTR

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.scatter(lengths, matches, color='tab:blue', alpha=0.6)
    top = max(lengths)
    ax.plot([0, top], [0, slope * top], '--', color='gray', linewidth=1)
    # name the genes that are furthest above the line
    for i in sorted(range(len(genes)), key=lambda i: matches[i] / (slope * lengths[i]), reverse=True)[:5]:
        ax.annotate(genes[i], (lengths[i], matches[i]), xytext=(5, 5), textcoords='offset points', fontsize=8)
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.set_xlabel('3\' UTR length (nt)')
    ax.set_ylabel(f'average number of {kind} matches per miRNA')
    ax.set_title(f'{kind}: {len(genes)} genes')
    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT_FOLDER, f'seed_matches_{kind}.svg'), dpi=150)
    plt.close(fig)

def output_comparison(all_stats):
    # all_stats = {gene: gene_stats}, per seed type a scatterplot of the matches and a histogram for every other metric
    # writes main_outputs/{metric}_{kind}.svg
    os.makedirs(OUTPUT_FOLDER, exist_ok=True)
    for kind in SEED_TYPES:
        output_matches_scatter(all_stats, kind)
        for metric, label in METRICS:
            values = [stats[kind][metric] for stats in all_stats.values() if stats[kind][metric] is not None]
            if not values:
                continue
            fig, ax = plt.subplots(figsize=(10, 5))
            counts, edges, bars = ax.hist(values, bins=min(20, len(values)), color='tab:blue', edgecolor='white')
            ax.bar_label(bars)
            ax.set_xlabel(label.format(kind=kind))
            ax.set_ylabel('number of genes')
            ax.set_title(f'{kind}: {len(values)} genes')
            fig.tight_layout()
            fig.savefig(os.path.join(OUTPUT_FOLDER, f'{metric}_{kind}.svg'), dpi=150)
            plt.close(fig)

if __name__ == '__main__':
    start = time.perf_counter()

    parser = argparse.ArgumentParser(description=f'runs everything for the genes in {GENES_DIR}/ (all of them if none are named)')
    parser.add_argument('mirnas', help='miRNAs file')
    parser.add_argument('genes', nargs='*', help=f'gene names, reads {GENES_DIR}/{{gene}}.gb, default is every .gb file in {GENES_DIR}/')
    parser.add_argument('--targetscan', help='TargetScan results file (one gene) or folder with {gene}.txt for each gene (optional)')
    args = parser.parse_args()

    try:
        genes = args.genes or all_genes()
        families = read_families(args.mirnas) if args.targetscan else None
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')
    if not genes:
        sys.exit(f'Error: no .gb files in {GENES_DIR}/')
    if args.targetscan and not os.path.isdir(args.targetscan) and len(genes) != 1:
        sys.exit('Error: --targetscan is one file, so it only works with one gene, use a folder with {gene}.txt for several')

    all_stats = {}
    failed = []
    for number, gene in enumerate(genes, start=1):
        print(f'[{number}/{len(genes)}] {gene}')
        try:
            p, t = read_files(args.mirnas, gene)
            ts_file = targetscan_file(args.targetscan, gene)
            if args.targetscan and ts_file is None:
                print(f'{gene}: no TargetScan file, the comparison is skipped')
            targetscan = read_targetscan(ts_file) if ts_file else None

            # everything goes in outputs/{gene}
            naive = seed_and_extend.run(p, t, gene, families, targetscan)   # {gene}_naive, with the TargetScan comparison if given
            indel_rows = indels.run(p, t, gene)                             # {gene}_indels
            snp = mutations.run(p, t, gene, 'SNP')                          # {gene}_mutated_SNP
            mutated_indels = mutations.run(p, t, gene, 'indels', indel_rows)   # {gene}_mutated_indels
            all_stats[gene] = gene_stats(p, t, naive, indel_rows, snp, mutated_indels)
        except (ValueError, OSError) as e:                                  # one bad gene does not stop the rest
            print(f'Error: {gene}: {e}')
            failed.append(gene)

    if all_stats:
        output_comparison(all_stats)

    end = time.perf_counter()
    if failed:
        print(f'failed: {", ".join(failed)}')
    print(f'time = {end - start} seconds')