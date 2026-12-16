import os
import sys
import random
from collections import Counter
import matplotlib.pyplot as plt
from read_inputs import read_files, OUTPUT_DIR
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

def best_edit_distances(rows):
    # {name: smallest edit distance outside the seed over that miRNA's seed matches}
    best = {}
    for r in rows:
        best[r['name']] = min(r['distance'], best.get(r['name'], r['distance']))
    return best

def run(p, t, gene, mode, ref_rows_by_kind=None):
    # everything for one gene goes in outputs/{gene}, this part in outputs/{gene}/{gene}_mutated_{mode}
    # ref_rows_by_kind = the result of indels.run for the same p and t, if it is there the reference is not aligned again
    # returns {kind: (reference, mutated)}, each {name: best distance}: the hamming distance in SNP mode,
    # the edit distance in indels mode
    folder = os.path.join(OUTPUT_DIR, gene, f'{gene}_mutated_{mode}')
    os.makedirs(folder, exist_ok=True)

    random.seed(42)
    mutated, made = mutate(t, mode)

    distances = {}
    for kind in SEED_TYPES:
        output_seed(p, mutated, kind, folder)
        if mode == 'SNP':
            output_seed_and_extend(p, mutated, kind, folder)
            ref_d = best_distances(p, ungapped_results(p, t, kind), kind)
            var_d = best_distances(p, ungapped_results(p, mutated, kind), kind)
            output_scatter(ref_d, var_d, mode, kind, folder)
            distances[kind] = (ref_d, var_d)
        else:
            rows = analyze_indels(p, mutated, kind)
            output_indels(rows, kind, folder)
            ref_rows = ref_rows_by_kind[kind] if ref_rows_by_kind else analyze_indels(p, t, kind)
            output_scatter(best_distances(p, gapped_results(ref_rows), kind),
                           best_distances(p, gapped_results(rows), kind), mode, kind, folder)
            distances[kind] = (best_edit_distances(ref_rows), best_edit_distances(rows))
    return distances

if __name__ == '__main__':
    if len(sys.argv) != 4 or sys.argv[3] not in MODES:
        sys.exit('usage: python mutations.py [miRNAs file] [gene name, reads genes/{gene}.gb] [SNP or indels]')

    try:
        p, t = read_files(sys.argv[1], sys.argv[2])
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')

    run(p, t, sys.argv[2], sys.argv[3])