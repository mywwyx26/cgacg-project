import os
import re
import sys

FOLDER = os.path.join('GP', 'Transcripts')

def read_gene(path):
    # the gene is the first /gene="..." line under FEATURES, for example /gene="ICAM1"
    # it is found by the word FEATURES and the qualifier, not by a line number
    in_features = False
    with open(path, 'r', errors='replace') as file:
        for line in file:
            if line.startswith('FEATURES'):
                in_features = True
            elif in_features:
                match = re.match(r'\s*/gene="([^"]+)"', line)
                if match:
                    return match.group(1)
            if line.startswith('ORIGIN'):    # the sequence starts, the features are over
                break
    return None

def safe_name(gene):
    return re.sub(r'[^A-Za-z0-9._-]', '_', gene.strip())

def rename_all(folder, dry_run=False):
    renamed = skipped = 0
    planned = set()   # new names already given out in this run (matters for --dry-run, where nothing is renamed)
    for filename in sorted(os.listdir(folder)):
        path = os.path.join(folder, filename)
        if not (os.path.isfile(path) and filename.endswith('.gb')):
            continue

        gene = read_gene(path)
        if gene is None:
            print(f'skipped {filename}: no /gene line under FEATURES')
            skipped += 1
            continue

        new_name = safe_name(gene) + '.gb'
        if new_name == filename:
            continue
        new_path = os.path.join(folder, new_name)
        if os.path.exists(new_path) or new_name in planned:
            print(f'skipped {filename}: {new_name} already exists')
            skipped += 1
            continue

        print(f'{filename} -> {new_name}')
        planned.add(new_name)
        if not dry_run:
            os.rename(path, new_path)
        renamed += 1
    print(f'{"would rename" if dry_run else "renamed"} {renamed}, skipped {skipped}')

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if a != '--dry-run']
    if len(args) > 1:
        sys.exit(f'usage: python renaming.py [folder, default {FOLDER}] [--dry-run]')
    folder = args[0] if args else FOLDER
    try:
        rename_all(folder, '--dry-run' in sys.argv)
    except OSError as e:
        sys.exit(f'Error: {e}')