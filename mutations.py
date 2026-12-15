import os
import sys
import random
from collections import Counter
import matplotlib.pyplot as plt
from read_inputs import read_files
from seed_and_extend import SEED_TYPES, seed_len, seed_and_extend, output_seed, output_seed_and_extend
from indels import analyze_indels, output_indels

MODES = ('SNP', 'indels')
# human ratios: substitutions to indels 5:1, deletions to insertions 3:1
# so out of 24 mutations: 20 substitutions, 3 deletions, 1 insertion
KINDS, WEIGHTS = ('S', 'D', 'I'), (20, 3, 1)

def mutate(t, mode, rate=0.01):
    # SNP: substitutions only. indels: each mutation is a substitution, deletion or insertion, picked by WEIGHTS
    # rate is the total for all of them. returns the mutated sequence and how many of each happened
    mutated = list(t)
    made = Counter()
    bases = 'ACGU'   # read_files turns T into U
    for i in range(len(mutated)):
        if random.random() < rate:
            choice = 'S' if mode == 'SNP' else random.choices(KINDS, weights=WEIGHTS)[0]
            made[choice] += 1
            if choice == 'S':
                mutated[i] = random.choice([b for b in bases if b != mutated[i]])
            elif choice == 'I':
                mutated[i] += random.choice(bases)   # insert after this nucleotide
            else:
                mutated[i] = ''                      # delete
    return ''.join(mutated), made

def best_distances(p, results, kind):
    # results: (name, matched positions outside the seed) for every seed match
    # {name: number of nucleotides outside the seed that did not match at that miRNA's best site}
    best = {}
    for name, locs in results:
        distance = len(p[name][1]) - seed_len(kind) - len(locs)
        best[name] = min(distance, best.get(name, distance))
    return best

def ungapped_results(p, t, kind):
    return [(name, locs) for name, offsets in seed_and_extend(p, t, kind).items() for locs in offsets.values()]

def gapped_results(rows):
    return [(r['name'], r['locs']) for r in rows]

def output_scatter(ref_d, var_d, mode, kind, folder):
    # many miRNAs land on the same point, so size and label each point by how many there are
    counts = Counter((ref_d[name], var_d[name]) for name in ref_d.keys() & var_d.keys())
    what = 'hamming distance' if mode == 'SNP' else 'unmatched nucleotides (bulges allowed)'

    fig, ax = plt.subplots(figsize=(8, 8))
    if counts:
        x, y = zip(*counts)
        most = max(counts.values())
        ax.scatter(x, y, s=[20 + 400 * c / most for c in counts.values()], color='tab:blue', alpha=0.6)
        for point, c in counts.items():
            ax.annotate(str(c), point, xytext=(7, 7), textcoords='offset points', fontsize=8)
        lims = [min(x + y) - 1, max(x + y) + 1]
        ax.plot(lims, lims, '--', color='gray', linewidth=1)   # on this line = unchanged
        ax.set_xlim(lims)
        ax.set_ylim(lims)
    ax.set_xlabel(f'{what}, reference')
    ax.set_ylabel(f'{what}, mutated')
    ax.set_title(f'{kind}: miRNAs found in both (n = {sum(counts.values())})')
    fig.tight_layout()
    fig.savefig(os.path.join(folder, f'scatter_{kind}.svg'))
    plt.close(fig)

def run(p, t, gene, mode):
    # everything for one gene goes in the {gene} folder, this part in {gene}/{gene}_mutated_{mode}
    folder = os.path.join(gene, f'{gene}_mutated_{mode}')
    os.makedirs(folder, exist_ok=True)

    random.seed(42)
    mutated, made = mutate(t, mode)
    print(f'{gene} {mode}: {made["S"]} substitutions, {made["D"]} deletions, {made["I"]} insertions in {len(t)} nt')

    for kind in SEED_TYPES:
        output_seed(p, mutated, kind, folder)
        if mode == 'SNP':
            output_seed_and_extend(p, mutated, kind, folder)
            ref_results = ungapped_results(p, t, kind)
            var_results = ungapped_results(p, mutated, kind)
        else:
            rows = analyze_indels(p, mutated, kind)
            output_indels(rows, kind, folder)
            ref_results = gapped_results(analyze_indels(p, t, kind))
            var_results = gapped_results(rows)
        output_scatter(best_distances(p, ref_results, kind), best_distances(p, var_results, kind), mode, kind, folder)

if __name__ == '__main__':
    if len(sys.argv) != 4 or sys.argv[3] not in MODES:
        sys.exit('usage: python mutations.py [miRNAs file] [gene name, reads genes/{gene}.gb] [SNP or indels]')

    try:
        p, t = read_files(sys.argv[1], sys.argv[2])
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')

    run(p, t, sys.argv[2], sys.argv[3])