"""
Writes tests/reference/gemmi.json: distances, B-factors, occupancies, the experiment method and the resolution of atoms
of the test files, read and computed by gemmi, a program that shares no code with this tool. The pairs are chosen here
from the file by a seeded random generator and by the contacts of the first metal. Run it from the root of the
repository with a Python that has gemmi:

    python scripts/make_reference_values.py

The tool is not imported. A test then reads the same files with the tool and compares. MIT licence.
"""
import json
import os
import random
import sys

import gemmi

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# file, model number (1 for the first), alternate location letter that is kept, number of near and of random pairs
FILES = [
    ('tests/data/9BV6.cif', 1, 'A', 150),
    ('tests/fixtures/valid/pocket.cif', 1, 'A', 40),
    ('tests/fixtures/valid/pocket.pdb', 1, 'A', 40),
    ('tests/fixtures/valid/alternate_location.cif', 1, 'A', 30),
    ('tests/fixtures/valid/two_models.cif', 2, 'A', 30),
    ('tests/fixtures/valid/nmr.pdb', 2, 'A', 30),
    ('tests/fixtures/valid/insertion_code.cif', 1, 'A', 30),
    ('tests/fixtures/valid/negative_number.cif', 1, 'A', 30),
    ('tests/fixtures/valid/coarse.cif', 1, 'A', 30),
    ('tests/fixtures/valid/hydrogens.cif', 1, 'A', 30),
]
SEED = 20261224


def rid(res, chain, is_cif):
    cid = res.subchain if is_cif else chain.name
    return '%s:%d%s:%s' % (cid, res.seqid.num, res.seqid.icode.strip(), res.name)


def read(path, number, letter):
    is_cif = path.endswith('.cif')
    st = gemmi.read_structure(os.path.join(ROOT, path))
    model = st[number - 1]
    atoms = []
    for chain in model:
        for res in chain:
            for a in res:
                if a.altloc not in ('\0', letter):
                    continue
                atoms.append(('%s:%s' % (rid(res, chain, is_cif), a.name), a))
    method = None
    resolution = st.resolution
    if is_cif:
        block = gemmi.cif.read(os.path.join(ROOT, path)).sole_block()
        v = block.find_value('_exptl.method')
        method = v.strip("'") if v else None
        for item in ('_refine.ls_d_res_high', '_em_3d_reconstruction.resolution'):
            w = block.find_value(item)
            if w and w not in ('?', '.'):
                resolution = float(w)
                break
    else:
        for line in open(os.path.join(ROOT, path)):
            if line.startswith('EXPDTA'):
                method = line[10:].strip()
    return resolution, atoms, method


def main():
    rng = random.Random(SEED)
    out = {'gemmi': gemmi.__version__, 'seed': SEED, 'files': {}}
    for path, number, letter, count in FILES:
        resolution, atoms, method = read(path, number, letter)
        ids = [i for i, _ in atoms]
        assert len(set(ids)) == len(ids), path
        pairs = set()
        seen = set()
        metals = [k for k, (i, a) in enumerate(atoms) if a.element.is_metal and a.element.name not in ('Na', 'Mg', 'K', 'Ca')]
        for k in metals[:1]:
            for j in range(len(atoms)):
                if j != k and atoms[k][1].pos.dist(atoms[j][1].pos) < 6.0 and not atoms[j][1].element.name == 'H':
                    pairs.add((k, j))
        for _ in range(count):
            k = rng.randrange(len(atoms))
            near = [j for j in range(len(atoms)) if j != k and atoms[k][1].pos.dist(atoms[j][1].pos) < 5.0]
            if near:
                pairs.add((k, rng.choice(near)))
        for _ in range(count):
            k, j = rng.sample(range(len(atoms)), 2)
            pairs.add((k, j))
        rows = []
        for k, j in sorted(pairs):
            if frozenset((k, j)) in seen:
                continue
            seen.add(frozenset((k, j)))
            a, b = atoms[k][1], atoms[j][1]
            rows.append([ids[k], ids[j], a.pos.dist(b.pos), a.b_iso, b.b_iso, a.occ, b.occ])
        out['files'][path] = {'method': method, 'resolution': resolution, 'model': number, 'altloc': letter,
                              'atoms': len(atoms), 'pairs': rows}
    with open(os.path.join(ROOT, 'tests', 'reference', 'gemmi.json'), 'w') as f:
        json.dump(out, f, sort_keys=True, indent=0)
        f.write('\n')
    print({k: len(v['pairs']) for k, v in out['files'].items()})


if __name__ == '__main__':
    sys.exit(main())
