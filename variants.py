import argparse
import csv
import difflib
from collections import Counter
import os
import re
import sys
import time
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from read_inputs import GENES_DIR, COMP, read_files, read_mirnas, prepare_inputs
from seed_and_extend import SEED_TYPES, seed_len, kmer_of, analyze_kmers
import seed_and_extend
import indels

VARIANT_OUTPUT_DIR = 'variant_outputs'   # everything goes in variant_outputs/{name}/, apart from the normal outputs/
SITES_ONLY = '_H1'                       # the sites plot only uses the sequences whose name ends with this (haplotype 1)
BAR_SIZE = 30                            # the comparison plots show this many sequences or miRNAs

def mean(values):
    return sum(values) / len(values) if values else None

def summarize(p, t, naive, rows_by_kind):
    # what the comparison needs from the two run functions, nothing else is kept in memory (there can be thousands of sequences)
    summary = {}
    for kind in SEED_TYPES:
        best_edit = {}                                   # {miRNA: smallest edit distance of its seed matches}
        for r in rows_by_kind[kind]:
            best_edit[r['name']] = min(r['distance'], best_edit.get(r['name'], r['distance']))
        summary[kind] = {
            'utr_length': len(t),
            'matches': {name: len(offsets) for name, offsets in naive[kind].items() if offsets},   # {miRNA: number of seed matches}
            'best_edit': best_edit,
            'hamming': mean([len(p[name][1]) - seed_len(kind) - len(locs)
                             for name, offsets in naive[kind].items() for locs in offsets.values()]),
            'edit': mean([r['distance'] for r in rows_by_kind[kind]]),
        }
    return summary

def stacked_bars(ax, labels, gained, lost, changed):
    # one horizontal bar for every label, the first label at the top
    y = range(len(labels))
    ax.barh(y, gained, color='tab:blue', label='gained')
    ax.barh(y, lost, left=gained, color='tab:orange', label='lost')
    ax.barh(y, changed, left=[g + l for g, l in zip(gained, lost)], color='tab:gray', label='changed')
    ax.set_yticks(y, labels, fontsize=8)
    ax.invert_yaxis()

def output_comparison(summaries, baseline):
    # compares every sequence with the baseline (the reference, or the first sequence if there is none)
    # a miRNA is gained = a seed match that the baseline does not have, lost = the baseline has it and this sequence does not,
    # changed = both have it but with a different number of matches or a different smallest edit distance
    # writes in variant_outputs/
    #   comparison_summary.csv       a row for every sequence and seed type
    #   comparison_by_sequence.svg   the BAR_SIZE sequences with the most differences, how many miRNAs are gained, lost and changed
    #   comparison_by_mirna.svg      the BAR_SIZE miRNAs that are different in the most sequences, in how many sequences
    #   comparison_sites.svg         for every miRNA the number of seed matches (sites) in the baseline against the variant, only the H1 sequences
    base = summaries[baseline]
    summary_rows = []
    per_sequence = {}   # {sequence: {seed type: (gained, lost, changed)}}
    per_mirna = {}      # {seed type: {miRNA: [gained, lost, changed]}}, in how many sequences
    sites = {kind: Counter() for kind in SEED_TYPES}   # {seed type: {(sites in the baseline, sites in the variant): number of miRNAs}}
    for name, summary in summaries.items():
        for kind in SEED_TYPES:
            now, before = summary[kind], base[kind]
            gained = set(now['matches']) - set(before['matches'])
            lost = set(before['matches']) - set(now['matches'])
            changed = {mirna for mirna in set(now['matches']) & set(before['matches'])
                       if now['matches'][mirna] != before['matches'][mirna] or now['best_edit'][mirna] != before['best_edit'][mirna]}
            summary_rows.append([name, kind, now['utr_length'], sum(now['matches'].values()), len(now['matches']),
                                 now['hamming'], now['edit'],
                                 None if name == baseline else len(gained), None if name == baseline else len(lost),
                                 None if name == baseline else len(changed)])
            if name != baseline:
                per_sequence.setdefault(name, {})[kind] = (len(gained), len(lost), len(changed))
                if name.endswith(SITES_ONLY):
                    for mirna in set(now['matches']) | set(before['matches']):   # a miRNA with no site in both is left out
                        sites[kind][(before['matches'].get(mirna, 0), now['matches'].get(mirna, 0))] += 1
                counts = per_mirna.setdefault(kind, {})
                for column, mirnas in enumerate((gained, lost, changed)):
                    for mirna in mirnas:
                        counts.setdefault(mirna, [0, 0, 0])[column] += 1

    with open(os.path.join(VARIANT_OUTPUT_DIR, 'comparison_summary.csv'), 'w', newline='') as file:
        table = csv.writer(file)
        table.writerow(['sequence', 'seed_type', 'utr_length', 'seed_matches', 'miRNAs_with_a_match', 'average_hamming_distance',
                        'average_edit_distance', f'miRNAs_gained_vs_{baseline}', f'miRNAs_lost_vs_{baseline}',
                        f'miRNAs_changed_vs_{baseline}'])
        table.writerows(summary_rows)
    print(f'compared with {baseline}: comparison_summary.csv')
    if not per_sequence:                                 # only the baseline, nothing to compare
        return

    # the sequences with the most differences, one panel for each seed type
    total = {name: sum(sum(counts) for counts in kinds.values()) for name, kinds in per_sequence.items()}
    top = sorted(total, key=lambda name: -total[name])[:BAR_SIZE]
    fig, axes = plt.subplots(1, len(SEED_TYPES), figsize=(15, 0.3 * len(top) + 2.5), sharey=True)
    for ax, kind in zip(axes, SEED_TYPES):
        counts = [per_sequence[name].get(kind, (0, 0, 0)) for name in top]
        stacked_bars(ax, top, *zip(*counts))
        ax.set_title(kind)
        ax.set_xlabel('number of miRNAs')
    axes[0].legend(loc='lower right')
    fig.suptitle(f'differences from {baseline}: the {len(top)} sequences with the most differences (out of {len(per_sequence)})')
    fig.tight_layout()
    fig.savefig(os.path.join(VARIANT_OUTPUT_DIR, 'comparison_by_sequence.svg'))
    plt.close(fig)

    # the miRNAs that are different in the most sequences, the top ones are different for each seed type
    fig, axes = plt.subplots(1, len(SEED_TYPES), figsize=(15, 0.3 * min(BAR_SIZE, max(len(c) for c in per_mirna.values())) + 2.5))
    for ax, kind in zip(axes, SEED_TYPES):
        counts = per_mirna.get(kind, {})
        top = sorted(counts, key=lambda mirna: -sum(counts[mirna]))[:BAR_SIZE]
        stacked_bars(ax, top, *zip(*[counts[mirna] for mirna in top])) if top else None
        ax.set_title(kind)
        ax.set_xlabel('number of sequences')
    axes[0].legend(loc='lower right')
    fig.suptitle(f'differences from {baseline}: the miRNAs that are different in the most sequences')
    fig.tight_layout()
    fig.savefig(os.path.join(VARIANT_OUTPUT_DIR, 'comparison_by_mirna.svg'))
    plt.close(fig)

    # sites of a miRNA in the baseline against the variant, all the H1 variants together, a point on the line = the same number of sites
    # the number next to a point is how many miRNAs (of every H1 variant) it is, gained is on the left edge and lost on the bottom
    fig, axes = plt.subplots(1, len(SEED_TYPES), figsize=(15, 6))
    for ax, kind in zip(axes, SEED_TYPES):
        points = sites[kind]
        if points:
            x, y = zip(*points)
            most = max(points.values())
            ax.scatter(x, y, s=[20 + 400 * (c / most) ** 0.5 for c in points.values()], color='tab:blue', alpha=0.6)
            for point, c in points.items():
                ax.annotate(str(c), point, xytext=(7, 7), textcoords='offset points', fontsize=8)
            top = max(x + y) + 0.5
            ax.plot([-0.5, top], [-0.5, top], '--', color='gray', linewidth=1)   # on this line = unchanged
            ax.set_xlim(-0.5, top)
            ax.set_ylim(-0.5, top)
            ax.xaxis.set_major_locator(MaxNLocator(integer=True))
            ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_box_aspect(1)                             # square, the same scale on both axes (the limits are the same)
        ax.set_title(kind)
        ax.set_xlabel(f'number of sites in {baseline}')
        ax.set_ylabel('number of sites in the variant')
    h1 = sum(name.endswith(SITES_ONLY) for name in per_sequence)
    fig.suptitle(f'sites of each miRNA, {baseline} against {h1} H1 variants (miRNAs without a site in both are left out)')
    fig.tight_layout()
    fig.savefig(os.path.join(VARIANT_OUTPUT_DIR, 'comparison_sites.svg'))
    plt.close(fig)

def seed_sites(p, t, name, kind):
    # where the seed of one miRNA matches in t (offsets, first nucleotide = 0)
    return sorted(analyze_kmers({name: p[name]}, t, kind)[0][name])

def corresponding(a, b, position):
    # the position in b that is the same place as a position in a, the two sequences only differ by a few variants
    low, high = max(0, position - 200), min(len(a), position + 200)
    b_low, b_high = max(0, low - 40), min(len(b), high + 40)
    matcher = difflib.SequenceMatcher(None, a[low:high], b[b_low:b_high], autojunk=False)
    i = position - low
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if i1 <= i < i2:
            if tag == 'equal':
                return b_low + j1 + (i - i1)
            return b_low + j1 + min(i - i1, max(j2 - j1 - 1, 0))
    return position

def difference_text(a, b, position, length, a_name, b_name, in_b=False):
    # the two sequences around the seed (30 nucleotides on both sides), the variants are marked with *, - = not there
    # position is the seed in a, or in b if in_b (the window always covers the seed, so a sequence that ends before it still shows the seed of the other)
    if in_b:
        b_low, b_high = max(0, position - 30), min(len(b), position + length + 30)
        a_low, a_high = corresponding(b, a, b_low), min(len(a), corresponding(b, a, b_high - 1) + 1)
    else:
        a_low, a_high = max(0, position - 30), min(len(a), position + length + 30)
        b_low, b_high = corresponding(a, b, a_low), min(len(b), corresponding(a, b, a_high - 1) + 1)
    top = middle = bottom = ''
    matcher = difflib.SequenceMatcher(None, a[a_low:a_high], b[b_low:b_high], autojunk=False)
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        x, y = a[a_low:a_high][i1:i2], b[b_low:b_high][j1:j2]
        width = max(len(x), len(y))
        top, bottom = top + x.ljust(width, '-'), bottom + y.ljust(width, '-')
        middle += ('|' if tag == 'equal' else '*') * width
    return (f'{a_name:<20}5\' {top} 3\'\n{"":<23}{middle}\n{b_name:<20}5\' {bottom} 3\'\n'
            f'(3\' UTR positions {a_low + 1} to {a_high} of {a_name}, {b_low + 1} to {b_high} of {b_name})\n')

def ungapped_text(rc, t, offset, kind):
    # the miRNA (reverse complement) against t where its seed starts at offset, no bulges
    # = a seed nucleotide that matches, x = a seed nucleotide that does not match, | a match outside the seed, a space a mismatch,
    # - = not there, t has already ended
    n = len(rc)
    s = indels.seed_start(n, kind)
    start = offset - s
    segment = ''.join(t[start + i] if 0 <= start + i < len(t) else '-' for i in range(n))
    marks = ''
    for i in range(n):
        in_seed = s <= i < s + seed_len(kind)
        wanted = 'A' if (kind != '7mer-m8' and i == n - 1) else rc[i]       # the seed asks for an A opposite miRNA position 1
        if segment[i] == '-':
            marks += '-'
        elif in_seed:
            marks += '=' if segment[i] == wanted else 'x'
        else:
            marks += '|' if segment[i] == rc[i] else ' '
    return (f'{"reverse complement":<20}5\' {rc} 3\'\n{"":<23}{marks}\n{"3\' UTR":<20}5\' {segment} 3\'\n'
            f'(3\' UTR positions {start + 1} to {start + n}, {len(t)} nt long)\n')

def why_text(rc, t, offset, kind, name):
    # in words, why the seed of the miRNA does not match in t at offset (the place of the seed in the other sequence)
    n = len(rc)
    s = indels.seed_start(n, kind)
    k = seed_len(kind)
    start = offset - s
    first, last = offset + 1, offset + k                                    # the seed, 3' UTR positions, first nucleotide = 1
    gone = [i for i in range(s, s + k) if not 0 <= start + i < len(t)]
    if gone:
        covered = k - len(gone)
        where = (f'only the first {covered} of the {k} seed nucleotides are in the sequence' if covered
                 else f'none of the {k} seed nucleotides is in the sequence')
        return (f'the 3\' UTR of {name} is {len(t)} nt long and ends before the seed would be (positions {first} to {last}), '
                f'{where}')
    wrong = []
    for i in range(s, s + k):
        wanted = 'A' if (kind != '7mer-m8' and i == n - 1) else rc[i]
        if t[start + i] != wanted:
            wrong.append(f'position {start + i + 1} is {t[start + i]} and the seed needs {wanted}')
    return f'in {name} the seed (positions {first} to {last}) has {len(wrong)} nucleotide(s) that do not match: ' + ', '.join(wrong)

def best_alignment(p, t, name, kind):
    # (seed offset, alignment with bulges) of the seed match of this miRNA with the smallest edit distance
    best = None
    for offset in seed_sites(p, t, name, kind):
        r = indels.align_match(p[name][1], t, offset, kind)
        if best is None or r['distance'] < best[1]['distance']:
            best = (offset, r)
    return best

def output_examples(p, sequences, summaries, baseline):
    # writes variant_outputs/examples.txt: one miRNA where a variant changes the seed match (gained or lost) and one where the
    # seed matches in both and only the edit distance is different, with the sequences, the first one that is found
    # (8mer first, then 7mer-m8, then 7mer-A1) in the first variant that has one
    base = summaries[baseline]
    seed_example = edit_example = None
    for name, summary in summaries.items():
        if name == baseline:
            continue
        for kind in ('8mer', '7mer-m8', '7mer-A1'):
            now, before = summary[kind], base[kind]
            if seed_example is None:
                different = sorted(set(now['matches']) ^ set(before['matches']))
                if different:
                    seed_example = (name, kind, different[0])
            if edit_example is None:
                same_seed = sorted(m for m in set(now['matches']) & set(before['matches'])
                                   if now['matches'][m] == before['matches'][m] and now['best_edit'][m] != before['best_edit'][m])
                if same_seed:
                    edit_example = (name, kind, same_seed[0])

    def header(variant, kind, mirna):
        site = p[mirna][0]
        return (f'miRNA: {mirna}\nmature sequence (5\' to 3\'): {p[mirna][1]}\n'
                f'reverse complement (what it pairs with in the 3\' UTR, 5\' to 3\'): {p[mirna][1].translate(COMP)[::-1]}\n'
                f'seed type: {kind}, the seed needs {kmer_of(site, kind)} in the 3\' UTR\n'
                f'compared: {baseline} (baseline) and {variant}\n')

    with open(os.path.join(VARIANT_OUTPUT_DIR, 'examples.txt'), 'w') as file:
        file.write('= seed nucleotide that matches, x = seed nucleotide that does not match, | matched outside the seed,\n')
        file.write('space = mismatch or skipped, - = not there (the 3\' UTR has ended, or only to line the sequences up), * = where the sequences are different\n\n')

        file.write('EXAMPLE 1: a variant changes the seed match\n\n')
        if seed_example is None:
            file.write('no miRNA has a different seed match in any variant\n\n')
        else:
            variant, kind, mirna = seed_example
            gained = mirna in summaries[variant][kind]['matches']       # the variant has the seed match, the baseline does not
            has, lacks = (variant, baseline) if gained else (baseline, variant)
            rc = p[mirna][1].translate(COMP)[::-1]
            offset = seed_sites(p, sequences[has], mirna, kind)[0]
            other = corresponding(sequences[has], sequences[lacks], offset)
            file.write(header(variant, kind, mirna))
            file.write(f'result: the seed matches in {has} and not in {lacks} ({"gained" if gained else "lost"} in {variant})\n')
            file.write(f'why: {why_text(rc, sequences[lacks], other, kind, lacks)}\n\n')
            file.write('the sequences around the seed\n')
            file.write(difference_text(sequences[baseline], sequences[variant], offset, seed_len(kind), baseline, variant,
                                       in_b=gained) + '\n')
            file.write(f'{has}, the seed matches\n' + ungapped_text(rc, sequences[has], offset, kind) + '\n')
            file.write(f'{lacks}, the seed does not match\n' + ungapped_text(rc, sequences[lacks], other, kind) + '\n')

        file.write('EXAMPLE 2: the seed matches in both, the edit distance is different\n\n')
        if edit_example is None:
            file.write('no miRNA has the same seed match in a variant and a different edit distance\n')
        else:
            variant, kind, mirna = edit_example
            file.write(header(variant, kind, mirna))
            offset_base, r_base = best_alignment(p, sequences[baseline], mirna, kind)
            offset_var, r_var = best_alignment(p, sequences[variant], mirna, kind)
            file.write(f'result: edit distance outside the seed {r_base["distance"]} in {baseline} and {r_var["distance"]} in {variant}\n\n')
            file.write('the sequences around the seed\n')
            file.write(difference_text(sequences[baseline], sequences[variant], offset_base, seed_len(kind), baseline, variant) + '\n')
            for name, t, offset, r in ((baseline, sequences[baseline], offset_base, r_base), (variant, sequences[variant], offset_var, r_var)):
                r['offset'] = offset
                file.write(f'{name}, seed at 3\' UTR positions {offset + 1} to {offset + seed_len(kind)}, with bulges allowed\n')
                file.write(indels.alignment_text(r, t, kind))
                file.write(f'matches outside the seed: {len(r["locs"])}, edit distance: {r["distance"]}, '
                           f'skipped miRNA nt: {r["bulged_mirna"]}, skipped UTR nt: {r["bulged_utr"]}\n\n')
    print('examples.txt')

def read_fasta(path):
    # {name: sequence}, the name is the first word of the > line, made safe for a folder name
    # a sequence can go over several lines
    records = {}
    name = None
    with open(path, 'r') as file:
        for line in file:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                words = line[1:].split()
                if not words:
                    raise ValueError(f'{path}: a > line without a name')
                name = re.sub(r'[^A-Za-z0-9._-]', '_', words[0])
                if name in records:
                    raise ValueError(f'{path}: the name {name} is there twice')
                records[name] = []
            elif name is None:
                raise ValueError(f'{path}: a sequence before the first > line')
            else:
                records[name].append(line)
    if not records:
        raise ValueError(f'{path}: no sequences')
    return {name: ''.join(parts) for name, parts in records.items()}

FASTA_ENDINGS = ('.fa', '.fasta', '.fna', '.fas')

def read_all_fasta(paths):
    # {name: sequence} for the FASTA files and the folders of FASTA files, the name is the name of the file without .fa
    # (HG00096_H1.fa -> HG00096_H1), the > lines are not used because they can be the same in every file,
    # a file with more than one sequence adds the name of the sequence: {file}_{sequence}
    files = []
    for path in paths:
        if os.path.isdir(path):
            files += sorted(os.path.join(path, f) for f in os.listdir(path) if f.lower().endswith(FASTA_ENDINGS))
        else:
            files.append(path)
    if not files:
        raise ValueError('no FASTA files')

    sequences = {}
    for file in files:
        stem = re.sub(r'[^A-Za-z0-9._-]', '_', os.path.splitext(os.path.basename(file))[0])
        records = read_fasta(file)
        for record, sequence in records.items():
            name = stem if len(records) == 1 else f'{stem}_{record}'
            if name in sequences:
                raise ValueError(f'{file}: the name {name} is used twice, the files need different names')
            sequences[name] = sequence
    return sequences

if __name__ == '__main__':
    start = time.perf_counter()

    # python variants.py miR_Family_Info.txt ref_tp53_3utr.fa HG00096_H1.fa HG00096_H2.fa --reference TP53 --minus-strand
    parser = argparse.ArgumentParser(description='the seed and extend and indels analyses for every sequence in the FASTA files, '
                                                 f'in {VARIANT_OUTPUT_DIR}/')
    parser.add_argument('mirnas', help='miRNAs file')
    parser.add_argument('fasta', nargs='+', help='FASTA files or folders with FASTA files, one 3\' UTR sequence for each person or haplotype, '
                                                 'in the direction of the mRNA, each is named after its file (HG00096_H1.fa -> HG00096_H1)')
    parser.add_argument('--reference', help=f'gene name, also runs the normal {GENES_DIR}/{{gene}}.gb here, so it can be compared with the variants')
    parser.add_argument('--minus-strand', action='store_true', help='the sequences are from the genome of a minus strand gene (like TP53), reverse complement them first')
    parser.add_argument('--limit', type=int, help='only the first N sequences')
    args = parser.parse_args()

    try:
        records = read_all_fasta(args.fasta)
        if args.limit:
            records = dict(list(records.items())[:args.limit])
        # {name: normalized 3' UTR}, the reference first
        sequences = {}
        if args.reference:
            p, sequences[args.reference] = read_files(args.mirnas, args.reference)
        else:
            p = None
        for name, sequence in records.items():
            if name in sequences:
                raise ValueError(f'{name} is in the FASTA files and is also the name of the reference')
            if p is None:                                           # the miRNAs are prepared once, with the first sequence
                p, sequences[name] = prepare_inputs(read_mirnas(args.mirnas), sequence)
            else:
                sequences[name] = prepare_inputs({}, sequence)[1]   # only makes it upper case, U instead of T and checks it
            if args.minus_strand:
                sequences[name] = sequences[name][::-1].translate(COMP)
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')

    failed = []
    summaries = {}
    for number, (name, t) in enumerate(sequences.items(), start=1):
        print(f'[{number}/{len(sequences)}] {name} ({len(t)} nt)')
        try:
            naive = seed_and_extend.run(p, t, name, output_dir=VARIANT_OUTPUT_DIR)       # {name}_naive
            rows_by_kind = indels.run(p, t, name, output_dir=VARIANT_OUTPUT_DIR)         # {name}_indels
            summaries[name] = summarize(p, t, naive, rows_by_kind)
        except (ValueError, OSError) as e:                                   # one bad sequence does not stop the rest
            print(f'Error: {name}: {e}')
            failed.append(name)

    baseline = next(iter(sequences))                  # the reference if there is one, else the first sequence
    if baseline in summaries:
        output_comparison(summaries, baseline)
        output_examples(p, sequences, summaries, baseline)
    else:
        print(f'no comparison: {baseline} failed')

    end = time.perf_counter()
    if failed:
        print(f'failed: {", ".join(failed)}')
    print(f'time = {end - start} seconds')