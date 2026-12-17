import argparse
import csv
import os
import re
import sys
import time
import matplotlib.pyplot as plt
from read_inputs import GENES_DIR, COMP, read_files, read_mirnas, prepare_inputs
from seed_and_extend import SEED_TYPES, seed_len
import seed_and_extend
import indels

VARIANT_OUTPUT_DIR = 'variant_outputs'   # everything goes in variant_outputs/{name}/, apart from the normal outputs/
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
    base = summaries[baseline]
    summary_rows = []
    per_sequence = {}   # {sequence: {seed type: (gained, lost, changed)}}
    per_mirna = {}      # {seed type: {miRNA: [gained, lost, changed]}}, in how many sequences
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
    else:
        print(f'no comparison: {baseline} failed')

    end = time.perf_counter()
    if failed:
        print(f'failed: {", ".join(failed)}')
    print(f'time = {end - start} seconds')