import os
import sys
import random
import matplotlib.pyplot as plt
from read_inputs import read_files, COMP, OUTPUT_DIR
from seed_and_extend import SEED_TYPES, seed_len, analyze_kmers, seed_and_extend, longest_run

MAX_DEL = 2    # miRNA bulge: up to 2 miRNA nucleotides in a row are skipped
MAX_INS = 7    # 3' UTR bulge: up to 7 UTR nucleotides in a row are skipped
MAX_GAPS = 2   # at most 2 bulges of each kind outside the seed (2 miRNA and 2 UTR, 4 total)

def extend_gaps(q, x, max_del=MAX_DEL, max_ins=MAX_INS, max_gaps=MAX_GAPS):
    # q = the miRNA part outside the seed, x = the 3' UTR, both start at the seed and go away from it
    # no sequence is changed, nucleotides are only skipped. skipped ones are not compared and not counted
    # M = q[i] lines up with x[j] (match or mismatch), D = skip q[i], I = skip x[j]
    # the best alignment has the most matches, then the fewest bulges, then the fewest skipped nucleotides
    # cells[i][j] = {(miRNA bulges, UTR bulges, last move, length of current bulge): (score, previous (i, j, state))}
    # score = (matches, -skipped), i and j = number of characters of q and x used
    n = len(q)
    m = min(len(x), n + max_gaps * max_ins)          # further than this can't be reached
    cells = [[{} for _ in range(m + 1)] for _ in range(n + 1)]
    cells[0][0][(0, 0, 'M', 0)] = ((0, 0), None)

    def put(i, j, state, score, prev):
        if state not in cells[i][j] or score > cells[i][j][state][0]:
            cells[i][j][state] = (score, prev)

    for i in range(n + 1):
        for j in range(m + 1):
            for state, (score, _) in cells[i][j].items():
                dels, inss, last, run = state
                matches, skipped = score
                here = (i, j, state)
                if i < n and j < m:                  # q[i] and x[j] line up
                    put(i + 1, j + 1, (dels, inss, 'M', 0), (matches + (q[i] == x[j]), skipped), here)
                for move, limit, ni, nj in (('D', max_del, i + 1, j), ('I', max_ins, i, j + 1)):
                    if ni > n or nj > m:
                        continue
                    new_dels = dels + (move == 'D' and last != 'D')   # a different move than before starts a new bulge
                    new_inss = inss + (move == 'I' and last != 'I')
                    new_run = run + 1 if last == move else 1
                    if new_dels <= max_gaps and new_inss <= max_gaps and new_run <= limit:
                        put(ni, nj, (new_dels, new_inss, move, new_run), (matches, skipped - 1), here)
    return cells

def best_end(cells):
    # (i, j, state) of the best alignment, it can stop anywhere
    ends = []
    for i, row in enumerate(cells):
        for j, cell in enumerate(row):
            for state, ((matches, skipped), _) in cell.items():
                ends.append(((matches, -(state[0] + state[1]), skipped, i, -j), (i, j, state)))
    return max(ends)[1]

def traceback(cells):
    # list of (move, i, j) from the seed outward, i and j are the indices in q and x that the move looked at
    i, j, state = best_end(cells)
    path = []
    while cells[i][j][state][1] is not None:
        pi, pj, pstate = cells[i][j][state][1]
        path.append((state[2], pi, pj))
        i, j, state = pi, pj, pstate
    return path[::-1]

def seed_start(n, kind):
    # where the seed starts in the miRNA as it appears in t, same as in seed_and_extend
    return n - 7 if kind == '7mer-A1' else n - 8

def align_match(mature, t, offset, kind):
    # gapped extension of one seed match, offset = where the seed starts in t
    rc = mature.translate(COMP)[::-1]
    n = len(rc)
    s = seed_start(n, kind)
    q = rc[:s][::-1]                                 # miRNA outside the seed, going away from the seed
    x = t[:offset][::-1]                             # 3' UTR before the seed, going away from the seed
    cells = extend_gaps(q, x)
    path = traceback(cells)

    locs, run, longest, bulged_mirna, bulged_utr = [], 0, 0, 0, 0
    for move, i, j in path:
        if move == 'M' and q[i] == x[j]:
            locs.append(n - (s - 1 - i))             # miRNA position, 1 = 5' end
            run += 1
            longest = max(longest, run)
        else:
            run = 0                                  # a mismatch or a bulge ends the run
        bulged_mirna += move == 'D'
        bulged_utr += move == 'I'

    # 7mer-m8 has miRNA position 1 on the other side of the seed, compared directly without bulges
    after = offset + seed_len(kind)
    if kind == '7mer-m8' and after < len(t) and rc[-1] == t[after]:
        locs.append(1)
        longest = max(longest, 1)

    # edit distance outside the seed for this alignment: 1 for each mismatch and each skipped nucleotide
    # every miRNA nt outside the seed that did not match is a mismatch or skipped, skipped UTR nt are added on top
    distance = n - seed_len(kind) - len(locs) + bulged_utr

    return {'rc': rc, 's': s, 'q': q, 'x': x, 'cells': cells, 'path': path, 'locs': sorted(locs),
            'longest': longest, 'distance': distance, 'bulged_mirna': bulged_mirna, 'bulged_utr': bulged_utr}

def analyze_indels(p, t, kind):
    # one row per seed match (a miRNA at one position)
    ungapped = seed_and_extend(p, t, kind)
    rows = []
    for name, offsets in analyze_kmers(p, t, kind)[0].items():
        for offset in offsets:
            a = align_match(p[name][1], t, offset, kind)
            rows.append({'name': name, 'offset': offset, 'ungapped': len(ungapped[name][offset]), **a})
    rows.sort(key=lambda r: (-len(r['locs']), r['name'], r['offset']))
    return rows

def histogram(values, xlabel, path):
    counts = [0] * (max(values, default=0) + 1)
    for v in values:
        counts[v] += 1
    fig, ax = plt.subplots(figsize=(10, 5))
    bars = ax.bar(range(len(counts)), counts, color='tab:blue')
    ax.bar_label(bars)
    ax.set_xticks(range(len(counts)))
    ax.set_xlabel(xlabel)
    ax.set_ylabel('number of seed matches')
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)

def output_indels(rows, kind, folder):
    with open(os.path.join(folder, f'indels_{kind}.txt'), 'w') as file:
        file.write('miRNA\t3\' UTR seed position\tmatches outside seed (no bulges)\tmatches outside seed (bulges)\t'
                   'longest run\tedit distance\tskipped miRNA nt\tskipped UTR nt\tmatched miRNA positions\n')
        for r in rows:
            file.write(f'{r["name"]}\t{r["offset"] + 1}\t{r["ungapped"]}\t{len(r["locs"])}\t{r["longest"]}\t{r["distance"]}\t'
                       f'{r["bulged_mirna"]}\t{r["bulged_utr"]}\t{r["locs"]}\n')

    histogram([len(r['locs']) for r in rows],
              f'number of nucleotides that matched outside the {kind} seed (bulges allowed)',
              os.path.join(folder, f'matches_{kind}.svg'))
    histogram([r['distance'] for r in rows],
              f'edit distance outside the {kind} seed (mismatches + skipped nucleotides)',
              os.path.join(folder, f'edit_distance_{kind}.svg'))
    histogram([r['longest'] for r in rows],
              f'longest run of consecutive matching nucleotides outside the {kind} seed (bulges allowed)',
              os.path.join(folder, f'consecutive_{kind}.svg'))

def matrix_text(r):
    # rows = miRNA outside the seed, columns = 3' UTR, both read going away from the seed
    # each number = most matches possible when that many of each have been used, * = the chosen path
    q, x, cells = r['q'], r['x'], r['cells']
    on_path = {(0, 0)}
    for move, i, j in r['path']:
        on_path.add((i + (move != 'I'), j + (move != 'D')))

    width = len(cells[0])
    lines = [' ' * 8 + ''.join(f'{c:>4}' for c in ['-'] + list(x[:width - 1]))]
    for i, row in enumerate(cells):
        label = '-' if i == 0 else f'{q[i - 1]} {len(r["rc"]) - r["s"] + i:>2}'   # base and miRNA position
        values = []
        for j, cell in enumerate(row):
            if not cell:
                values.append(f'{".":>4}')           # not allowed by the rules
                continue
            best = max(score[0] for score, _ in cell.values())
            mark = '*' if (i, j) in on_path else ''
            values.append(f'{str(best) + mark:>4}')
        lines.append(f'{label:<8}' + ''.join(values))
    return '\n'.join(lines)

def alignment_text(r, t, kind):
    # written 5' to 3' like the 3' UTR, - = skipped on the other strand, only there to line them up
    rc, s, q, x = r['rc'], r['s'], r['q'], r['x']
    columns = []                                     # (miRNA, mark, UTR), from the seed outward
    i = j = 0
    for move, pi, pj in r['path']:
        if move == 'M':
            columns.append((q[pi], '|' if q[pi] == x[pj] else ' ', x[pj]))
            i, j = pi + 1, pj + 1
        elif move == 'D':
            columns.append((q[pi], ' ', '-'))
            i = pi + 1
        else:
            columns.append(('-', ' ', x[pj]))
            j = pj + 1
    while i < len(q):                                # what is left of the miRNA does not match anything
        columns.append((q[i], ' ', x[j] if j < len(x) else ' '))
        i += 1
        j += 1
    columns.reverse()

    length = seed_len(kind)
    for k in range(len(rc) - s):                     # the seed and whatever is after it
        pos = r['offset'] + k
        utr = t[pos] if pos < len(t) else ' '
        mark = '=' if k < length else ('|' if rc[s + k] == utr else ' ')
        columns.append((rc[s + k], mark, utr))

    top, marks, bottom = (''.join(col) for col in zip(*columns))
    return (f'{"reverse complement":<20}5\' {top} 3\'\n'
            f'{"":<23}{marks}\n'
            f'{"3\' UTR":<20}5\' {bottom} 3\'\n')

def output_matrix(rows_by_kind, p, t, folder, random_seed=None):
    # one random seed match that uses a bulge, writes matrix.txt
    everything = [(kind, r) for kind, rows in rows_by_kind.items() for r in rows]
    bulged = [(kind, r) for kind, r in everything if r['bulged_mirna'] or r['bulged_utr']]
    with open(os.path.join(folder, 'matrix.txt'), 'w') as file:
        if not everything:
            file.write('no seed matches\n')
            return
        kind, r = random.Random(random_seed).choice(bulged or everything)
        file.write(f'miRNA: {r["name"]}\n')
        file.write(f'mature sequence (5\' to 3\'): {p[r["name"]][1]}\n')
        file.write(f'seed type: {kind}, seed starts at 3\' UTR position {r["offset"] + 1}\n')
        file.write(f'rules outside the seed: at most {MAX_GAPS} miRNA bulges and {MAX_GAPS} UTR bulges, up to {MAX_DEL} miRNA nt or '
                   f'{MAX_INS} UTR nt skipped in each\n\n')
        file.write('rows: miRNA (reverse complement) with miRNA position, columns: 3\' UTR, both go away from the seed\n')
        file.write('number = most matches possible at that cell, * = chosen path, . = not allowed\n')
        file.write('down and right = compare two nucleotides, down = skip miRNA, right = skip UTR\n\n')
        file.write(matrix_text(r) + '\n\n')
        file.write(alignment_text(r, t, kind))
        file.write('\n= seed, | matched outside the seed, space = mismatch or skipped\n')
        file.write(f'matches outside the seed: {len(r["locs"])} (without bulges: {r["ungapped"]})\n')
        file.write(f'edit distance outside the seed: {r["distance"]}\n')
        file.write(f'skipped miRNA nt: {r["bulged_mirna"]}, skipped UTR nt: {r["bulged_utr"]}\n')

def run(p, t, gene, random_seed=None, output_dir=OUTPUT_DIR):
    # everything for one gene goes in {output_dir}/{gene}, this part in {output_dir}/{gene}/{gene}_indels
    folder = os.path.join(output_dir, gene, f'{gene}_indels')
    os.makedirs(folder, exist_ok=True)

    rows_by_kind = {}
    for kind in SEED_TYPES:
        rows_by_kind[kind] = analyze_indels(p, t, kind)
        output_indels(rows_by_kind[kind], kind, folder)

    output_matrix(rows_by_kind, p, t, folder, random_seed)

    return rows_by_kind

if __name__ == '__main__':
    if len(sys.argv) not in (3, 4):
        sys.exit('usage: python indels.py [miRNAs file] [gene name, reads genes/{gene}.gb] [random seed (optional)]')

    try:
        p, t = read_files(sys.argv[1], sys.argv[2])
        random_seed = int(sys.argv[3]) if len(sys.argv) == 4 else None
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')

    run(p, t, sys.argv[2], random_seed)