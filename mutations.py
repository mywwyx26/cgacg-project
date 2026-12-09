import os
import sys
import random
from collections import Counter
import matplotlib.pyplot as plt
from read_inputs import read_files
from seed_and_extend import SEED_TYPES, seed_len, seed_and_extend, output_seed, output_seed_and_extend

def mutate(t, rate=0.01):
    mutated = list(t)
    bases = 'ACGT'
    #choices = ['S', 'I', 'D']  # substitute, insert, delete

    for i in range(len(mutated)):
        if random.random() < rate:
            '''choice = random.choice(choices)
            if choice == 'S':
                mutated[i] = random.choice([b for b in bases if b != mutated[i]])
            elif choice == 'I':
                mutated[i] += random.choice(bases)
            else:
                mutated[i] = '''''
            mutated[i] = random.choice([b for b in bases if b != mutated[i]])
    return ''.join(mutated)

def best_distances(p, t, kind):
    # {name: hamming distance outside the seed at that miRNA's best site}, only miRNAs with a seed match
    best = {}
    for name, offsets in seed_and_extend(p, t, kind).items():
        if offsets:
            most = max(len(locs) for locs in offsets.values())
            best[name] = len(p[name][1]) - seed_len(kind) - most
    return best

def output_scatter(p, ref, var, kind, gene):
    ref_d = best_distances(p, ref, kind)
    var_d = best_distances(p, var, kind)
    # many miRNAs land on the same point, so size and label each point by how many there are
    counts = Counter((ref_d[name], var_d[name]) for name in ref_d.keys() & var_d.keys())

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
    ax.set_xlabel('hamming distance, reference')
    ax.set_ylabel('hamming distance, mutated')
    ax.set_title(f'{kind}: miRNAs found in both (n = {sum(counts.values())})')
    fig.tight_layout()
    fig.savefig(os.path.join(gene, f'scatter_{kind}.svg'))
    plt.close(fig)

if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit('usage: python mutations.py [miRNAs file] [sequence file]')

    try:
        p, t = read_files(sys.argv[1], sys.argv[2])
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')

    gene = os.path.splitext(os.path.basename(sys.argv[2]))[0] + '_mutated_SNP'  # gene name + _mutated
    os.makedirs(gene, exist_ok=True)

    random.seed(42)
    mutated = mutate(t)

    for kind in SEED_TYPES:
        output_seed(p, mutated, kind, gene)
        output_seed_and_extend(p, mutated, kind, gene)
        output_scatter(p, t, mutated, kind, gene)