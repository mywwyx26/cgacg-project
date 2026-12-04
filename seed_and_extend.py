import os
import sys
import matplotlib.pyplot as plt
from read_inputs import read_files, COMP

def build_index(t, k):
    index = {}
    for i in range(len(t) - k + 1):
        kmer = t[i:i + k]
        if kmer not in index:
            index[kmer] = [i]
        else:
            index[kmer].append(i)
    return index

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
    matches = {}              # {name: {offsets: [list of matched locations]}}
    coverage = [0] * len(t)   # position = number of matching miRNAs
    for name, (site, mature) in p.items():
        positions = index.get(kmer_of(site, k), [])
        matches[name] = {pos: [] for pos in positions}   # a new list for every offset
        for pos in positions:
            coverage[pos] += 1
    print(len(matches), "len matches")
    return matches, coverage

def seed_and_extend(p, t, k):
    # adding the list of matched miRNA positions to matches, outside of the seed, substitutions only
    # a position is 1-based from the 5' end of the miRNA (1 = first nucleotide), sorted
    # positions that hang off the end of t are not matches
    matches = analyze_kmers(p, t, k)[0]
    for name, offsets in matches.items():
        if not offsets:
            continue
        p_cur = p[name][1].translate(COMP)[::-1]   # mature sequence in t
        n = len(p_cur)
        # the seed starts at p_cur[s]: the 6mer is p_cur[n-7:n-1], the 7mer is p_cur[n-8:n-1],
        # the 8mer is p_cur[n-8:n] (the 7mer plus the A), so the seed is p_cur[s:s + k] for 6, 7 and 8
        s = n - 7 if k == 6 else n - 8

        for offset, locs in offsets.items():
            start = offset - s                     # where the whole miRNA starts in t
            for i in range(n):
                if s <= i < s + k:                 # the seed always matches
                    continue
                j = start + i
                if 0 <= j < len(t) and p_cur[i] == t[j]:
                    locs.append(n - i)             # p_cur[i] is miRNA position n - i
            locs.sort()
    return matches

def output_seed(p, t, k, gene):
    # writes {gene}/seed_{k}mer.md, plot_{k}mer.svg, histogram_{k}mer.svg, coverage_{k}mer.svg
    matches, coverage = analyze_kmers(p, t, k)
    with open(os.path.join(gene, f'seed_{k}mer.md'), 'w') as file:
        file.write(f'Human miRNAs: {len(p)}\n\n')
        file.write(f'Human miRNA families: {len({site for site, mature in p.values()})}\n\n')
        file.write('| miRNA | offset |\n')
        file.write('| --- | --- |\n')
        for name, offsets in matches.items():
            for offset in list(offsets):
                # add 1 to offsets bc python is 0 indexed but genes are 1 indexed
                file.write(f'| {name} | {offset + 1} |\n')
    offsets = [offset + 1 for positions in matches.values() for offset in positions]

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
    num_matches = [len(positions) for positions in list(matches.values())]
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

def longest_run(locs):
    # longest stretch of consecutive miRNA positions in a sorted list, 0 if the list is empty
    best = cur = 0
    prev = None
    for x in locs:
        cur = cur + 1 if prev is not None and x == prev + 1 else 1
        best = max(best, cur)
        prev = x
    return best

def output_seed_and_extend(p, t, k, gene):
    # one count per seed match (a miRNA at one offset), only the nucleotides outside the seed are counted
    # writes {gene}/matches_{k}mer.svg and consecutive_{k}mer.svg
    results = seed_and_extend(p, t, k)
    num_matches = []   # number of nucleotides that matched outside the seed
    longest = []       # longest run of consecutive matched nucleotides outside the seed
    for name, offsets in results.items():
        for offset, locs in offsets.items():
            num_matches.append(len(locs))
            longest.append(longest_run(locs))

    # number of seed matches with 0, 1, 2, ... matching nucleotides in the extension
    most = max(num_matches, default=0)
    counts = [0] * (most + 1)
    for c in num_matches:
        counts[c] += 1
    fig, ax = plt.subplots(figsize=(10, 5))
    bars = ax.bar(range(most + 1), counts, color='tab:blue')
    ax.bar_label(bars)
    ax.set_xticks(range(most + 1))
    ax.set_xlabel(f'number of nucleotides that matched outside the {k}-mer seed')
    ax.set_ylabel('number of seed matches')
    fig.tight_layout()
    fig.savefig(os.path.join(gene, f'matches_{k}mer.svg'), dpi=150)
    plt.close(fig)

    # number of seed matches by their longest run of consecutive matching nucleotides
    # a match with runs of 2 and 4 only goes in the 4 bin
    most = max(longest, default=0)
    counts = [0] * (most + 1)
    for c in longest:
        counts[c] += 1
    fig, ax = plt.subplots(figsize=(10, 5))
    bars = ax.bar(range(most + 1), counts, color='tab:blue')
    ax.bar_label(bars)
    ax.set_xticks(range(most + 1))
    ax.set_xlabel(f'longest run of consecutive matching nucleotides outside the {k}-mer seed')
    ax.set_ylabel('number of seed matches')
    fig.tight_layout()
    fig.savefig(os.path.join(gene, f'consecutive_{k}mer.svg'), dpi=150)
    plt.close(fig)

if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit('usage: python seed_and_extend.py [miRNAs file] [sequence file]')

    try:
        p, t = read_files(sys.argv[1], sys.argv[2])
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')

    gene = os.path.splitext(os.path.basename(sys.argv[2]))[0] # gene name = sequence file name without .gb
    os.makedirs(gene, exist_ok=True)

    output_seed(p, t, 6, gene)
    output_seed(p, t, 7, gene)
    output_seed(p, t, 8, gene)

    output_seed_and_extend(p, t, 6, gene)
    output_seed_and_extend(p, t, 7, gene)
    output_seed_and_extend(p, t, 8, gene)

    results = seed_and_extend(p, t, 6)
    for name, offsets in results.items():
        n = len(p[name][1]) - 6                    # positions outside the 6mer seed
        for offset, locs in offsets.items():
            print(f'{name}\tseed at t[{offset + 1}]\tmatches {len(locs)}\thamming distance {n - len(locs)}\tmiRNA positions {locs}')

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