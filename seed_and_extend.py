import os
import sys
import matplotlib.pyplot as plt
from read_inputs import read_files

def seed_boundaries(n, parts):
    # split range(n) into contiguous pieces whose lengths differ by at most 1
    base, extra = divmod(n, parts)
    bounds, start = [], 0
    for i in range(parts):
        length = base + (1 if i < extra else 0)
        bounds.append((start, start + length))
        start += length
    return bounds

def build_index(t, k):
    index = {}
    for i in range(len(t) - k + 1):
        kmer = t[i:i + k]
        if kmer not in index:
            index[kmer] = [i]
        else:
            index[kmer].append(i)
    return index

def best_match(p, window, max_ed):
    # semi-global alignment: all of p must align, but it may start/end anywhere in window
    n, m = len(p), len(window)
    prev = [0] * (m + 1)
    for i in range(1, n + 1):
        curr = [i] + [0] * m
        row_min = i
        for j in range(1, m + 1):
            cost = 0 if p[i - 1] == window[j - 1] else 1
            curr[j] = min(prev[j] + 1, curr[j - 1] + 1, prev[j - 1] + cost)
            if curr[j] < row_min:
                row_min = curr[j]
        if row_min > max_ed:
            return None
        prev = curr
    dist = min(prev)
    if dist > max_ed:
        return None
    return dist, prev.index(dist)

def seed_and_extend(max_ed, p, t, indexes=None):
    # indexes: optional dict {k: k-mer index of t}, pass for every miRNA on the same UTR so each index is only made once
    if indexes is None:
        indexes = {}
    hits = {}

    for off, end in seed_boundaries(len(p), max_ed + 1):
        k = end - off
        if k not in indexes:
            indexes[k] = build_index(t, k)
        seed = p[off:end]
        for idx in indexes[k].get(seed, []):
            lo = max(0, idx - off - max_ed)
            hi = min(len(t), idx - off + len(p) + max_ed)
            result = best_match(p, t[lo:hi], max_ed)
            if result:
                dist, e = result
                pos = lo + e
                if pos not in hits or dist < hits[pos]:
                    hits[pos] = dist
    return dict(sorted(hits.items()))

def kmer_of(site, k):
    # what to look for in t for one miRNA, site = reverse complement of Seed+m8 (miRNA positions 2-8)
    # 6mer: positions 2-7 -> site[1:]
    # 7mer: positions 2-8 (the full seed) -> site
    # 8mer: the 7mer plus an A opposite miRNA position 1, which sits right after the 7mer in t -> site + 'A'
    if k == 6:
        return site[1:]
    if k == 7:
        return site
    if k == 8:
        return site + 'A'
    raise ValueError(f'k must be 6, 7 or 8, got {k}')

def analyze_kmers(p, t, k):
    # p: {name: (site, mature)}, site = reverse complement of Seed+m8
    index = build_index(t, k)
    matches = {}              # miRNA -> list of 1-based offsets
    coverage = [0] * len(t)   # position -> number of matching miRNAs
    for name, (site, mature) in p.items():
        positions = index.get(kmer_of(site, k), [])
        matches[name] = [pos + 1 for pos in positions]
        for pos in positions:
            coverage[pos] += 1
    return matches, coverage

def output(p, t, k, gene):
    # gene: folder (made in read_inputs) that the output files are written to
    # writes {gene}/seed_{k}mer.md, plot_{k}mer.svg, histogram_{k}mer.svg, coverage_{k}mer.svg
    matches, coverage = analyze_kmers(p, t, k)
    with open(os.path.join(gene, f'seed_{k}mer.md'), 'w') as file:
        file.write(f'Human miRNAs: {len(p)}\n\n')
        file.write(f'Human miRNA families: {len({site for site, mature in p.values()})}\n\n')
        file.write('| miRNA | offset |\n')
        file.write('| --- | --- |\n')
        for name, offsets in matches.items():
            for offset in offsets:
                file.write(f'| {name} | {offset} |\n')
    offsets = [offset for positions in matches.values() for offset in positions]

    # matches along the 3' UTR
    fig, ax = plt.subplots(figsize=(14, 2.5))
    ax.hlines(0, 1, len(t), color='black', linewidth=2)
    ax.scatter(offsets, [0] * len(offsets), marker='|', s=400, color='tab:blue', alpha=0.3)
    ax.set_xlim(1, len(t))
    ax.set_ylim(-1, 1)
    ax.set_yticks([])
    ax.set_xlabel('position in 3\' UTR (nt)')
    fig.tight_layout()
    fig.savefig(os.path.join(gene, f'plot_{k}mer.svg'), dpi=150)
    plt.close(fig)

    # number of miRNAs with 0, 1, 2, ... matches
    num_matches = [len(positions) for positions in matches.values()]
    most = max(num_matches, default=0)
    num_mirnas = [0] * (most + 1)
    for c in num_matches:
        num_mirnas[c] += 1
    fig, ax = plt.subplots(figsize=(8, 5))
    bars = ax.bar(range(most + 1), num_mirnas, color='tab:blue')
    ax.bar_label(bars)
    ax.set_xticks(range(most + 1))
    ax.set_xlabel(f'number of {k}-mer matches in 3\' UTR')
    ax.set_ylabel('number of miRNAs')
    fig.tight_layout()
    fig.savefig(os.path.join(gene, f'histogram_{k}mer.svg'), dpi=150)
    plt.close(fig)

    # number of miRNAs matching at each position
    fig, ax = plt.subplots(figsize=(14, 4))
    ax.bar(range(1, len(t) + 1), coverage, width=1, color='tab:blue')
    ax.set_xlim(1, len(t))
    ax.set_xlabel('position in 3\' UTR (nt)')
    ax.set_ylabel(f'number of miRNAs with {k}-mer matches')
    fig.tight_layout()
    fig.savefig(os.path.join(gene, f'coverage_{k}mer.svg'), dpi=150)
    plt.close(fig)

if __name__ == '__main__':
    if len(sys.argv) != 4:
        sys.exit('usage: python seed_and_extend.py [max edit distance] [miRNAs file] [sequence file]')

    try:
        max_ed = int(sys.argv[1])
    except ValueError:
        sys.exit(f'max edit distance must be an integer, got {sys.argv[1]!r}')
    
    try:
        max_ed, p, t = read_files(sys.argv[2], sys.argv[3], max_ed)
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')

    gene = os.path.splitext(os.path.basename(sys.argv[3]))[0] # gene name = sequence file name without .gb
    os.makedirs(gene, exist_ok=True)

    output(p, t, 6, gene)
    output(p, t, 7, gene)
    output(p, t, 8, gene)

    '''indexes = {}
    for name, (site, mature) in p.items():
        hits = seed_and_extend(max_ed, site, t, indexes)
        for end, dist in hits.items():
            print(f'{name}\tmatch ending at t[{end}] (exclusive)\tedit distance {dist}')'''

    print(len(p), 'length p')
    print(len(t), 'length t')

'''
currently has 6mer, also do 7mer and 8mer which is starts with A
then do the extend part
do 5 genes in total, could compare bar charts of how many mirnas matched total, length of 3' utr
extend and hamming distance, have at least one match, histogram of 0-15 matches, count consecutive (longest in a row)
consecutive: separate histogram of longest match, like if 2 then 4 only put it in the 4 bin
mirna might bend and attach at a later place (mirna 15 at gene 5 ish), skip 2-5 on mirna and on gene (consider later)
point mutation and insertion and deletion: introduce random mutations at some rate, each will be 1 at a time
tldr: 7mer, 8mer, extend, hamming
'''