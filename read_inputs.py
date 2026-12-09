import re
import sys

VALID = set('ACGU')
COMP = str.maketrans('ACGU', 'UGCA')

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
                start = int(line.split('..')[1])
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
    # TargetScan results for one gene, only the conserved sites are read
    # returns {family as TargetScan writes it: {'8mer': number, '7mer-m8': number, '7mer-A1': number}} for families with a conserved site
    sites = {}
    with open(targetscan, 'r') as file:
        next(file) # skip header line
        for line_num, line in enumerate(file, start=2):
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 5:
                raise ValueError(f'{targetscan} line {line_num}: expected at least 5 tab-separated fields, got {len(fields)}')
            try:
                total, eight, m8, a1 = (int(x) for x in fields[1:5])
            except ValueError:
                raise ValueError(f'{targetscan} line {line_num}: the conserved site counts must be integers, got {fields[1:5]}')
            if total == 0: # only conserved sites
                continue
            family = fields[0].strip()
            if family in sites:
                raise ValueError(f'{targetscan} line {line_num}: duplicate family {family!r}')
            sites[family] = {'8mer': eight, '7mer-m8': m8, '7mer-A1': a1}
    return sites

def read_files(mirna, sequence):
    p = read_mirnas(mirna)
    t = read_sequence(sequence)
    return prepare_inputs(p, t)

if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit('usage: python read_inputs.py [miRNAs file] [sequence file]')

    try:
        p, t = read_files(sys.argv[1], sys.argv[2])
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')
    print(len(p), len(t))