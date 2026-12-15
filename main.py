import argparse
import os
import sys
import time
from read_inputs import GENES_DIR, read_files, read_families, read_targetscan
import seed_and_extend
import indels
import mutations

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

    failed = []
    for number, gene in enumerate(genes, start=1):
        print(f'[{number}/{len(genes)}] {gene}')
        try:
            p, t = read_files(args.mirnas, gene)
            ts_file = targetscan_file(args.targetscan, gene)
            if args.targetscan and ts_file is None:
                print(f'{gene}: no TargetScan file, the comparison is skipped')
            targetscan = read_targetscan(ts_file) if ts_file else None

            # everything goes in the {gene} folder
            seed_and_extend.run(p, t, gene, families, targetscan)   # {gene}_naive, with the TargetScan comparison if given
            indels.run(p, t, gene)                                  # {gene}_indels
            for mode in mutations.MODES:                            # {gene}_mutated_SNP and {gene}_mutated_indels
                mutations.run(p, t, gene, mode)
        except (ValueError, OSError) as e:                          # one bad gene does not stop the rest
            print(f'Error: {gene}: {e}')
            failed.append(gene)

    end = time.perf_counter()
    if failed:
        print(f'failed: {", ".join(failed)}')
    print(f'time = {end - start} seconds')