import os
import re
import sys

VALID = set('ACGU')
COMP = str.maketrans('ACGU', 'UGCA')
GENES_DIR = 'genes'   # the sequence files are genes/{gene}.gb, for example genes/TP53.gb
OUTPUT_DIR = 'outputs'   # everything for a gene goes in outputs/{gene}, for example outputs/TP53

def prepare_inputs(p, t):
    # p: {name: (seed, mature)}, t: 3' UTR. Normalizes, validates, and reverse complements each seed
    t = t.strip().upper().replace('T', 'U')
    if len(t) == 0:
        raise ValueError('reference (t) must be non-empty')
    bad = set(t) - VALID
    if bad:
        raise ValueError(f'reference (t) contains invalid characters: {sorted(bad)}')

    prepared = {}
    for name, (seed, mature) in p.items():
        seed = seed.strip().upper().replace('T', 'U')
        mature = mature.strip().upper().replace('T', 'U')
        if len(seed) == 0:
            raise ValueError(f'{name}: query (p) must be non-empty')
        if len(seed) > len(t):
            raise ValueError(f'{name}: query length ({len(seed)}) must not exceed reference length ({len(t)})')
        bad = set(seed) - VALID
        if bad:
            raise ValueError(f'{name}: query (p) contains invalid characters: {sorted(bad)}')
        prepared[name] = (seed.translate(COMP)[::-1], mature)  # reverse complement of the seed
    return prepared, t

def read_mirnas(mirna):
    p = {}
    with open(mirna, 'r') as file:
        next(file) # skip header line
        for line in file:
            line = line.split()
            if line[2] != '9606': # human only
                continue
            p[line[3]] = (line[1], line[4])
    return p

def read_sequence(sequence):
    seq = []
    in_origin = False
    start = 0 # index of where 3' UTR starts
    with open(sequence, 'r') as file:
        for line in file:
            if line.startswith('//'):
                break
            if in_origin:
                seq.append(re.sub(r'[^A-Za-z]', '', line))
            elif line.startswith('ORIGIN'):
                in_origin = True
            elif line.strip().startswith('CDS '):
                try:
                    start = int(line.split('..')[1])
                except IndexError as e:
                    print(f'Error: {e}')
                    continue
    return ''.join(seq)[start:]

def family_key(family):
    # TargetScan writes let-7-5p/miR-98-5p where the miRNA file has let-7-5p/98-5p, so leave out miR- everywhere
    return '/'.join(part[4:] if part.startswith('miR-') else part for part in family.strip().split('/'))

def read_families(mirna):
    # {miRNA name: family}, human only like read_mirnas
    families = {}
    with open(mirna, 'r') as file:
        next(file) # skip header line
        for line in file:
            line = line.split()
            if line[2] != '9606': # human only
                continue
            families[line[3]] = family_key(line[0])
    return families

def read_targetscan(targetscan):
    # TargetScan results for one gene, both the conserved and the poorly conserved sites
    # returns {family as TargetScan writes it: {type: (conserved sites, poorly conserved sites)}} with the types
    # '8mer', '7mer-m8' and '7mer-A1' (TargetScan calls it 7mer-1A), the 6mers are not read
    sites = {}
    with open(targetscan, 'r') as file:
        next(file) # skip header line
        for line_num, line in enumerate(file, start=2):
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9:
                raise ValueError(f'{targetscan} line {line_num}: expected at least 9 tab-separated fields, got {len(fields)}')
            try:
                # the columns are the total, 8mer, 7mer-m8 and 7mer-1A sites, first for the conserved then for the poorly conserved
                c_total, c_8mer, c_m8, c_a1, p_total, p_8mer, p_m8, p_a1 = (int(x) for x in fields[1:9])
            except ValueError:
                raise ValueError(f'{targetscan} line {line_num}: the site counts must be integers, got {fields[1:9]}')
            family = fields[0].strip()
            if family in sites:
                raise ValueError(f'{targetscan} line {line_num}: duplicate family {family!r}')
            sites[family] = {'8mer': (c_8mer, p_8mer), '7mer-m8': (c_m8, p_m8), '7mer-A1': (c_a1, p_a1)}
    return sites

def read_files(mirna, gene):
    # gene is the gene name, the sequence is read from genes/{gene}.gb
    p = read_mirnas(mirna)
    t = read_sequence(os.path.join(GENES_DIR, f'{gene}.gb'))
    return prepare_inputs(p, t)

if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit('usage: python read_inputs.py [miRNAs file] [gene name, reads genes/{gene}.gb]')

    try:
        p, t = read_files(sys.argv[1], sys.argv[2])
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')
    print(len(p), len(t))