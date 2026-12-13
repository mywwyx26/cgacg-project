import os
import sys
import matplotlib.pyplot as plt
from read_inputs import read_files, read_families, read_targetscan, family_key, COMP

def build_index(t, k):
    index = {}
    for i in range(len(t) - k + 1):
        kmer = t[i:i + k]
        if kmer not in index:
            index[kmer] = [i]
        else:
            index[kmer].append(i)
    return index

SEED_TYPES = ('7mer-A1', '7mer-m8', '8mer')

def seed_len(kind):
    # number of nucleotides in t that have to match exactly
    return 8 if kind == '8mer' else 7

def kmer_of(site, kind):
    # what to look for in t for one miRNA, site = reverse complement of Seed+m8 (miRNA positions 2-8)
    # 7mer-A1: positions 2-7 plus an A opposite miRNA position 1, which sits right after them in t -> site[1:] + 'A'
    # 7mer-m8: positions 2-8 (the full seed) -> site
    # 8mer: the 7mer-m8 plus an A opposite miRNA position 1, which sits right after it in t -> site + 'A'
    if kind == '7mer-A1':
        return site[1:] + 'A'
    if kind == '7mer-m8':
        return site
    if kind == '8mer':
        return site + 'A'
    raise ValueError(f'seed type must be one of {SEED_TYPES}, got {kind!r}')

def analyze_kmers(p, t, kind):
    # p: {name: (site, mature)}, site = reverse complement of Seed+m8
    index = build_index(t, seed_len(kind))
    matches = {}              # {name: {offsets: [list of matched locations]}}
    coverage = [0] * len(t)   # position = number of matching miRNAs
    for name, (site, mature) in p.items():
        positions = index.get(kmer_of(site, kind), [])
        matches[name] = {pos: [] for pos in positions}   # a new list for every offset
        for pos in positions:
            coverage[pos] += 1
    return matches, coverage

def seed_and_extend(p, t, kind):
    # adding the list of matched miRNA positions to matches, outside of the seed, substitutions only
    # a position is 1-based from the 5' end of the miRNA (1 = first nucleotide), sorted
    # positions that hang off the end of t are not matches
    matches = analyze_kmers(p, t, kind)[0]
    for name, offsets in matches.items():
        if not offsets:
            continue
        p_cur = p[name][1].translate(COMP)[::-1]   # mature sequence in t
        n = len(p_cur)
        # the seed starts at p_cur[s]: the 7mer-A1 is p_cur[n-7:n] (positions 2-7 plus the A at position 1),
        # the 7mer-m8 is p_cur[n-8:n-1], the 8mer is p_cur[n-8:n], so the seed is p_cur[s:s + seed_len(kind)]
        s = n - 7 if kind == '7mer-A1' else n - 8

        for offset, locs in offsets.items():
            start = offset - s                     # where the whole miRNA starts in t
            for i in range(n):
                if s <= i < s + seed_len(kind):    # the seed always matches
                    continue
                j = start + i
                if 0 <= j < len(t) and p_cur[i] == t[j]:
                    locs.append(n - i)             # p_cur[i] is miRNA position n - i
            locs.sort()
    return matches

def output_seed(p, t, kind, gene):
    # writes {gene}/seed_{kind}.md, plot_{kind}.svg, histogram_{kind}.svg, coverage_{kind}.svg
    matches, coverage = analyze_kmers(p, t, kind)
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
    fig.savefig(os.path.join(gene, f'plot_{kind}.svg'), dpi=150)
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
    ax.set_xlabel(f'number of {kind} matches in 3\' UTR')
    ax.set_ylabel('number of miRNAs')
    fig.tight_layout()
    fig.savefig(os.path.join(gene, f'histogram_{kind}.svg'), dpi=150)
    plt.close(fig)

    # number of miRNAs matching at each position
    fig, ax = plt.subplots(figsize=(14, 4))
    ax.bar(range(1, len(t) + 1), coverage, width=1, color='tab:blue')
    ax.set_xlim(1, len(t))
    ax.set_xlabel('position in 3\' UTR (nt)')
    ax.set_ylabel(f'number of miRNAs with {kind} matches')
    fig.tight_layout()
    fig.savefig(os.path.join(gene, f'coverage_{kind}.svg'), dpi=150)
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

def output_seed_and_extend(p, t, kind, gene):
    # one count per seed match (a miRNA at one offset), only the nucleotides outside the seed are counted
    # writes {gene}/matches_{kind}.svg and consecutive_{kind}.svg
    results = seed_and_extend(p, t, kind)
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
    ax.set_xlabel(f'number of nucleotides that matched outside the {kind} seed')
    ax.set_ylabel('number of seed matches')
    fig.tight_layout()
    fig.savefig(os.path.join(gene, f'matches_{kind}.svg'), dpi=150)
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
    ax.set_xlabel(f'longest run of consecutive matching nucleotides outside the {kind} seed')
    ax.set_ylabel('number of seed matches')
    fig.tight_layout()
    fig.savefig(os.path.join(gene, f'consecutive_{kind}.svg'), dpi=150)
    plt.close(fig)

def output_venn(p, t, gene):
    # counts seed matches by which seed types they are, nothing is drawn, only the numbers
    # a match is a miRNA at one position in t, so a miRNA that matches twice is counted twice
    # the same match found as 7mer-A1 and as 7mer-m8 is one match (it is the 8mer), so every match is counted once
    # writes {gene}/venndiagram.txt
    a1_matches = analyze_kmers(p, t, '7mer-A1')[0]
    m8_matches = analyze_kmers(p, t, '7mer-m8')[0]
    e8_matches = analyze_kmers(p, t, '8mer')[0]
    eight = both = only_a1 = only_m8 = 0     # both = 7mer-A1 and 7mer-m8 but not 8mer
    mirnas_a1 = mirnas_m8 = mirnas_8 = mirnas_none = 0
    for name in p:
        # a match is where it starts as a 7mer-m8, the 7mer-A1 starts one later in t
        a1 = {offset - 1 for offset in a1_matches[name]}
        m8 = set(m8_matches[name])
        e8 = set(e8_matches[name])
        eight += len(e8)
        both += len((a1 & m8) - e8)
        only_a1 += len(a1 - m8)
        only_m8 += len(m8 - a1)
        mirnas_a1 += bool(a1)
        mirnas_m8 += bool(m8)
        mirnas_8 += bool(e8)
        mirnas_none += not (a1 or m8)
    total = eight + both + only_a1 + only_m8

    with open(os.path.join(gene, 'venndiagram.txt'), 'w') as file:
        file.write(f'{gene} seed matches, counted per match (a miRNA at one position in the 3\' UTR)\n')
        file.write('a miRNA that matches in more than one place is counted more than once\n\n')
        file.write('Venn diagram regions, every match is in exactly one\n')
        file.write(f'8mer (also has 7mer-A1 and 7mer-m8): {eight}\n')
        file.write(f'7mer-A1 and 7mer-m8 but not 8mer: {both}\n')
        file.write(f'only 7mer-A1: {only_a1}\n')
        file.write(f'only 7mer-m8: {only_m8}\n')
        file.write(f'total matches: {total}\n\n')
        file.write('Venn diagram circles\n')
        file.write(f'has 7mer-A1 match (includes 8mer): {eight + both + only_a1}\n')
        file.write(f'has 7mer-m8 match (includes 8mer): {eight + both + only_m8}\n')
        file.write(f'has 8mer match: {eight}\n\n')
        file.write(f'miRNAs, out of {len(p)} human miRNAs (these do not add up to {len(p)} because a miRNA can have several types)\n')
        file.write(f'with at least one 7mer-A1 match: {mirnas_a1}\n')
        file.write(f'with at least one 7mer-m8 match: {mirnas_m8}\n')
        file.write(f'with at least one 8mer match: {mirnas_8}\n')
        file.write(f'with no seed match: {mirnas_none}\n')

def output_example(p, t, gene, kind='7mer-m8', min_run=1):
    # picks one seed match to show on the slides, it needs at least min_run consecutive matching nucleotides
    # outside the seed and the whole miRNA has to be inside t, of those it takes the one with the longest run
    # writes {gene}/example.txt
    results = seed_and_extend(p, t, kind)
    best = None
    for name, offsets in results.items():
        n = len(p[name][1])
        s = n - 7 if kind == '7mer-A1' else n - 8   # where the seed starts in the miRNA as it appears in t
        for offset, locs in offsets.items():
            start = offset - s                        # where the whole miRNA starts in t
            run = longest_run(locs)
            if run < min_run or start < 0 or start + n > len(t):
                continue
            if best is None or (run, len(locs)) > best[0]:
                best = ((run, len(locs)), name, offset, locs, start)

    with open(os.path.join(gene, 'example.txt'), 'w') as file:
        if best is None:
            file.write(f'no {kind} match with at least {min_run} consecutive matching nucleotides outside the seed\n')
            return
        (run, num), name, offset, locs, start = best
        site, mature = p[name]
        n = len(mature)
        s = n - 7 if kind == '7mer-A1' else n - 8
        seed = site.translate(COMP)[::-1]             # Seed+m8 as it is in the miRNA, 5' to 3'
        rc = mature.translate(COMP)[::-1]             # reverse complement, what the miRNA pairs with in t
        seg = t[start:start + n]                      # the part of the 3' UTR it matches with
        # = is the seed, | is a nucleotide outside the seed that matched, a space is a mismatch
        marks = ''.join('=' if s <= i < s + seed_len(kind) else ('|' if rc[i] == seg[i] else ' ') for i in range(n))
        rest = n - seed_len(kind)
        file.write(f'miRNA: {name}\n')
        file.write(f'Seed+m8 (miRNA positions 2-8, 5\' to 3\'): {seed}\n')
        file.write(f'seed type: {kind}\n')
        file.write(f'mature sequence (5\' to 3\'): {mature}\n')
        file.write(f'reverse complement of the mature sequence (5\' to 3\'): {rc}\n\n')
        file.write(f'3\' UTR positions {start + 1} to {start + n} (1 is the first nucleotide of the 3\' UTR)\n')
        file.write(f'seed matches at positions {offset + 1} to {offset + seed_len(kind)}\n\n')
        label_rc = 'reverse complement'.ljust(20) + '5\' '
        label_utr = '3\' UTR'.ljust(20) + '5\' '
        file.write(f'{label_rc}{rc} 3\'\n')
        file.write(f'{" " * len(label_rc)}{marks}\n')
        file.write(f'{label_utr}{seg} 3\'\n\n')
        file.write(f'= seed, | matched outside the seed, space = mismatch\n')
        file.write(f'matched miRNA positions outside the seed: {locs}\n')
        file.write(f'matches outside the seed: {num} of {rest}, hamming distance {rest - num}\n')
        file.write(f'longest run of consecutive matches: {run}\n')

def output_8mer_extend(p, t, gene):
    # writes {gene}/8mer_extend.txt, one line per 8mer match, most matches outside the seed first
    results = seed_and_extend(p, t, '8mer')
    rows = [(name, len(locs), offset + 1)
            for name, offsets in results.items()
            for offset, locs in offsets.items()]
    rows.sort(key=lambda r: (-r[1], r[0], r[2]))   # most matches, then name, then position

    with open(os.path.join(gene, '8mer_extend.txt'), 'w') as file:
        file.write('miRNA\tmatches outside 8mer seed\t3\' UTR position\n')
        for name, num, pos in rows:
            file.write(f'{name}\t{num}\t{pos}\n')

def output_targetscan(p, t, gene, families, targetscan):
    # compares my seed only matches with all the sites that TargetScan found in the same 3' UTR,
    # the conserved and the poorly conserved ones, TargetScan 6mers are not compared
    # TargetScan puts every site in one type, so mine are split the same way: 8mer, 7mer-m8 without the A (7mer-m8),
    # 7mer-A1 without the 7mer-m8 (7mer-A1), the same as the regions in output_venn
    # miRNAs in a family have the same seed, so each family is counted once like TargetScan does
    # a type is matched when I found exactly as many sites as TargetScan has, conserved plus poorly conserved
    # families: {miRNA name: family} from read_families, targetscan: {family: {type: (conserved, poorly conserved)}} from read_targetscan
    # the names are made the same with family_key because TargetScan writes them a little differently
    # writes {gene}/targetscan_comparison.txt
    a1_matches = analyze_kmers(p, t, '7mer-A1')[0]
    m8_matches = analyze_kmers(p, t, '7mer-m8')[0]
    e8_matches = analyze_kmers(p, t, '8mer')[0]
    mine = {}                                  # {family: {type: number of seed only matches}}
    for name in p:
        family = families[name]
        if family in mine:
            continue
        a1 = {offset - 1 for offset in a1_matches[name]}   # starts one later in t than the 7mer-m8
        m8 = set(m8_matches[name])
        e8 = set(e8_matches[name])
        mine[family] = {'8mer': len(e8), '7mer-m8': len(m8 - a1), '7mer-A1': len(a1 - m8)}

    rows = []                                  # (family, type, conserved, poorly conserved, my matches or None, matched)
    for family, types in targetscan.items():
        for kind in SEED_TYPES:
            conserved, poorly = types[kind]
            if conserved + poorly == 0:
                continue
            key = family_key(family)
            found = mine[key][kind] if key in mine else None   # None = the family is not in the miRNA file
            rows.append((family, kind, conserved, poorly, found, found == conserved + poorly))

    with open(os.path.join(gene, 'targetscan_comparison.txt'), 'w') as file:
        file.write(f'{gene} seed only matches compared with all the sites from TargetScan (conserved and poorly conserved)\n')
        file.write(f'families and site types: {len(rows)}, matched: {sum(row[5] for row in rows)}\n\n')
        file.write('miRNA family\tsite type\tTargetScan conserved\tTargetScan poorly conserved\tTargetScan total\tmy seed only matches\tmatched\n')
        for family, kind, conserved, poorly, found, matched in rows:
            file.write(f'{family}\t{kind}\t{conserved}\t{poorly}\t{conserved + poorly}\t{"not in the miRNA file" if found is None else found}\t{"yes" if matched else "no"}\n')

if __name__ == '__main__':
    if len(sys.argv) not in (3, 4):
        sys.exit('usage: python seed_and_extend.py [miRNAs file] [sequence file] [TargetScan results file (optional)]')

    try:
        p, t = read_files(sys.argv[1], sys.argv[2])
        if len(sys.argv) == 4:
            families = read_families(sys.argv[1])
            targetscan = read_targetscan(sys.argv[3])
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')

    gene = os.path.splitext(os.path.basename(sys.argv[2]))[0] # gene name = sequence file name without .gb
    os.makedirs(gene, exist_ok=True)

    for kind in SEED_TYPES:
        output_seed(p, t, kind, gene)
        output_seed_and_extend(p, t, kind, gene)

    output_venn(p, t, gene)
    output_example(p, t, gene)
    output_8mer_extend(p, t, gene)

    if len(sys.argv) == 4:
        output_targetscan(p, t, gene, families, targetscan)

'''
get rid of 6mer (separate folder), do 6+A instead
venn diagram of 6+A, 7, 8, counts of how many, and count of how many didn't match (seed only)
print one that has some match to demonstrate on the slides
data slide: how many human mirnas, check size of all of them (22 mostly), size of 3' utr (1188)
dynamic programming: 3' utr can be 2 deletions - 7 insertions consecutively max 2x outside of seed
draw matrix for one example (just brute force one)
maybe try local alignment?
this means 3' utr can be 2 shorter - 7 longer
simulate point mutations at 1% in 3' utr, count mirnas that bind including extend, names of ones we lost vs ones we gained vs same
point mutation and insertion and deletion: introduce random mutations at some rate, each will be 1 at a time
just do this 1% thing once
find the ones that are in both, compare the edit distance on scatterplot of variant vs reference
print to file the 8mer with extend names with number of binding
do all of this except dynamic programming by sunday

7mer-A1, 7mer-m8, 8mer
'''