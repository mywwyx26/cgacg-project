import argparse
import csv
import os
import sys
import time
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from read_inputs import GENES_DIR, read_files, read_families, read_targetscan
from seed_and_extend import SEED_TYPES, seed_len
import seed_and_extend
import indels
import mutations

OUTPUT_FOLDER = 'main_outputs'
HEATMAP_SIZE = 50   # the heatmap has this many genes and this many miRNAs
BAR_SIZE = 30       # the bar charts have this many genes or miRNAs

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

def eight_mer_data(naive, indel_rows):
    # for the heatmaps: ({miRNA: number of 8mer matches in the gene}, {miRNA: smallest edit distance of its 8mer matches})
    counts = {name: len(offsets) for name, offsets in naive['8mer'].items() if offsets}   # matching twice counts twice
    best = {}
    for r in indel_rows['8mer']:
        best[r['name']] = min(r['distance'], best.get(r['name'], r['distance']))
    return counts, best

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

def output_8mer(mirna_names, data):
    # genes against miRNAs, only the 8mer, data = {gene: (counts, best edit distances)} from eight_mer_data
    # a gene is sorted by its number of 8mer matches (a miRNA that matches twice counts twice),
    # a miRNA by the number of genes it has an 8mer match in
    # writes in main_outputs/
    #   heatmap_8mer_edit_distance.csv   every gene and miRNA, the smallest edit distance outside the seed of the 8mer matches
    #                                    of that miRNA in that gene, blank = no 8mer match
    #   heatmap_8mer_edit_distance.svg   the top HEATMAP_SIZE genes and miRNAs of that table, darker = fewer edits
    #   mirnas_most_genes_8mer.svg       the BAR_SIZE miRNAs with an 8mer match in the most genes
    #   genes_most_8mer.svg              the BAR_SIZE genes with the most 8mer matches, colored by how good they are
    os.makedirs(OUTPUT_FOLDER, exist_ok=True)
    genes = list(data)
    column = {name: i for i, name in enumerate(mirna_names)}
    matches = np.zeros((len(genes), len(mirna_names)), dtype=np.int32)
    edit = np.full((len(genes), len(mirna_names)), np.nan, dtype=np.float32)    # nan = no 8mer match
    for i, gene in enumerate(genes):
        counts, best = data[gene]
        for name, c in counts.items():
            matches[i, column[name]] = c
        for name, d in best.items():
            edit[i, column[name]] = d

    gene_order = np.argsort(-matches.sum(axis=1), kind='stable')
    genes_hit = (matches > 0).sum(axis=0)                      # number of genes each miRNA has an 8mer match in
    mirna_order = np.lexsort((-matches.sum(axis=0), -genes_hit))   # most genes first, then most matches
    matches = matches[gene_order][:, mirna_order]
    edit = edit[gene_order][:, mirna_order]
    genes_hit = genes_hit[mirna_order]
    genes = [genes[i] for i in gene_order]
    names = [mirna_names[i] for i in mirna_order]
    totals = matches.sum(axis=1)                               # 8mer matches of each gene

    # how good the matches of a gene are: the average over its miRNAs of their smallest edit distance
    valid = ~np.isnan(edit)
    count = valid.sum(axis=1)
    average = np.where(count > 0, np.nansum(edit, axis=1) / np.maximum(count, 1), np.nan)

    # the table, every gene and miRNA in the order of the picture
    with open(os.path.join(OUTPUT_FOLDER, 'heatmap_8mer_edit_distance.csv'), 'w', newline='') as file:
        table = csv.writer(file)
        table.writerow(['gene', 'total_8mer_matches'] + names)
        for i, gene in enumerate(genes):
            table.writerow([gene, int(totals[i])] + ['' if np.isnan(v) else int(v) for v in edit[i].tolist()])

    # the lightest blue is left out, so a weak match can still be told from white = no match
    # the colors are reversed, the darkest is the smallest edit distance
    cmap = ListedColormap(plt.get_cmap('Blues')(np.linspace(0.15, 1, 256))[::-1])
    cmap.set_bad('white')                                      # no match
    label = 'smallest edit distance outside the 8mer seed (darker = fewer edits)'

    # the top genes against the top miRNAs, with their names
    g, m = min(HEATMAP_SIZE, len(genes)), min(HEATMAP_SIZE, len(names))
    fig, ax = plt.subplots(figsize=(12, 10))
    image = ax.imshow(np.ma.masked_invalid(edit[:g, :m]), aspect='auto', cmap=cmap, interpolation='nearest')
    fig.colorbar(image, ax=ax, label=label)
    ax.set_xticks(range(m), names[:m], rotation=90, fontsize=7)
    ax.set_yticks(range(g), genes[:g], fontsize=7)
    ax.set_xlabel('miRNAs, most genes with an 8mer match first')
    ax.set_ylabel('genes, most 8mer matches first')
    ax.set_title(f'8mer: top {g} genes and {m} miRNAs (out of {len(genes)} genes and {len(names)} miRNAs)')
    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT_FOLDER, 'heatmap_8mer_edit_distance.svg'), dpi=150)
    plt.close(fig)

    # the miRNAs with an 8mer match in the most genes
    top = min(BAR_SIZE, len(names))
    fig, ax = plt.subplots(figsize=(8, 0.3 * top + 1.5))
    bars = ax.barh(range(top), genes_hit[:top], color='tab:blue')
    ax.bar_label(bars)
    ax.set_yticks(range(top), names[:top], fontsize=8)
    ax.invert_yaxis()                                          # most genes at the top
    ax.set_xlabel('number of genes with an 8mer match')
    ax.set_title(f'8mer: top {top} miRNAs (out of {len(genes)} genes)')
    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT_FOLDER, 'mirnas_most_genes_8mer.svg'), dpi=150)
    plt.close(fig)

    # the genes with the most 8mer matches, the color is the average edit distance of their matches
    top = min(BAR_SIZE, len(genes))
    shown = average[:top]
    norm = plt.Normalize(np.nanmin(shown), np.nanmax(shown)) if np.isfinite(shown).any() else plt.Normalize(0, 1)
    fig, ax = plt.subplots(figsize=(9, 0.3 * top + 1.5))
    bars = ax.barh(range(top), totals[:top], color=cmap(norm(shown)))
    ax.bar_label(bars)
    ax.set_yticks(range(top), genes[:top], fontsize=8)
    ax.invert_yaxis()                                          # most matches at the top
    ax.set_xlabel('number of 8mer matches (a miRNA that matches twice counts twice)')
    ax.set_title(f'8mer: top {top} genes (out of {len(genes)})')
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax,
                 label='average of the smallest edit distances of its miRNAs (darker = fewer edits)')
    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT_FOLDER, 'genes_most_8mer.svg'), dpi=150)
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
    heatmap_data = {}
    mirna_names = []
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
            heatmap_data[gene] = eight_mer_data(naive, indel_rows)
            mirna_names = list(p)                                           # the same for every gene
        except (ValueError, OSError) as e:                                  # one bad gene does not stop the rest
            print(f'Error: {gene}: {e}')
            failed.append(gene)

    if all_stats:
        output_comparison(all_stats)
        output_8mer(mirna_names, heatmap_data)

    end = time.perf_counter()
    if failed:
        print(f'failed: {", ".join(failed)}')
    print(f'time = {end - start} seconds')