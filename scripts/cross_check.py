"""
Compare distance-figure with gemmi on files, distance by distance.

For each file this reads the file with this tool and with gemmi, takes pairs of atoms of the first model from a fixed seed
(atoms whose residue has one name in the model, whose atom name is unique in the residue and whose residue has no alternate
location), and compares the printed distance, the B-factor, the occupancy, the resolution and the method. Gemmi finds the
atoms by their coordinates in whole micro-Angstrom, so the comparison does not depend on how either program names a chain.
A file that the strict reader refuses is counted with its first code. Nothing is written. Run it with a Python that has gemmi,
for example:

    python scripts/cross_check.py FILE_OR_FOLDER ... [--pairs N] [--seed S]

It is not part of the test run, because the tests of the repository need no other package. MIT licence.
"""
import argparse
import collections
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

import gemmi  # noqa: E402

from distance_figure import api, scene, structure  # noqa: E402
from distance_figure.errors import Refusal  # noqa: E402

TOLERANCE = 0.0005 + 1e-6


def files_of(args):
    for a in args:
        if os.path.isdir(a):
            for root, _, names in os.walk(a):
                for n in sorted(names):
                    if n.lower().endswith(('.cif', '.pdb', '.ent')):
                        yield os.path.join(root, n)
        else:
            yield a


def gemmi_atoms(path):
    st = gemmi.read_structure(path)
    table = {}
    for model in st:
        for chain in model:
            for res in chain:
                for a in res:
                    p = a.pos
                    table.setdefault((round(p.x * 1e6), round(p.y * 1e6), round(p.z * 1e6)), []).append(a)
        break
    return st, table


def candidates(atoms, kind):
    by_id = structure.groups(atoms, kind)
    out = []
    for rid, residues in by_id.items():
        if len(residues) != 1 or any(a.alt for a in residues[0]):
            continue
        names = collections.Counter(structure.atom_name(a) for a in residues[0])
        out.extend('%s:%s' % (rid, structure.atom_name(a)) for a in residues[0] if names[structure.atom_name(a)] == 1)
    return out


def check(path, pairs, rng):
    with open(path, 'rb') as f:
        data = f.read()
    try:
        report, models, lines, kind = structure.read(data, None, None)
    except Refusal as e:
        return None, (e.detail.get('codes') or [e.code])[0]
    atoms = structure.pick_model(models, None)
    names = candidates(atoms, kind)
    if len(names) < 2:
        return None, 'too few atoms to pair'
    chosen, seen = [], set()
    for _ in range(pairs):
        a, b = rng.sample(names, 2)
        if frozenset((a, b)) not in seen:
            seen.add(frozenset((a, b)))
            chosen.append([a, b])
    try:
        opts = api.normalize(measure=chosen, altloc='first')
        picked = scene.select(atoms, kind, opts, structure.experiment(lines, kind))
    except Refusal as e:
        return None, e.code
    st, table = gemmi_atoms(path)
    worst, count, other = 0.0, 0, []
    by_name = {}
    for d in picked['drawn']:
        by_name[d['id']] = d['atom']
    for m in picked['measurements']:
        a, b = by_name[m['a']], by_name[m['b']]
        ga, gb = table.get((a.x, a.y, a.z)), table.get((b.x, b.y, b.z))
        if not ga or not gb or len(ga) != 1 or len(gb) != 1:
            other.append('atom not found by its coordinates')
            continue
        ga, gb = ga[0], gb[0]
        diff = abs(m['distance_milli'] / 1000.0 - ga.pos.dist(gb.pos))
        worst = max(worst, diff)
        count += 1
        if diff > TOLERANCE:
            other.append('distance differs by %.6f' % diff)
        for ours, theirs, what in ((m['b_factor_a'], ga.b_iso, 'B'), (m['b_factor_b'], gb.b_iso, 'B'),
                                   (m['occupancy_a'], ga.occ, 'occupancy'), (m['occupancy_b'], gb.occ, 'occupancy')):
            if ours is not None and abs(ours - theirs) > 0.005 + 1e-9:
                other.append('%s differs' % what)
    ours = picked['facts']['resolution']
    if st.resolution and ours is not None and abs(float(ours) - st.resolution) > 1e-9:
        other.append('resolution differs')
    if st.resolution and ours is None:
        other.append('resolution not read')
    methods = {v.upper() for k, v in st.info.items() if k == '_exptl.method'}
    if methods and set(picked['facts']['methods'] or []) != {m.strip("'") for m in methods}:
        other.append('method differs')
    return (count, worst, other), None


def main(argv):
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('paths', nargs='+')
    p.add_argument('--pairs', type=int, default=12, help='pairs for each file, at most 12')
    p.add_argument('--seed', type=int, default=20261224)
    args = p.parse_args(argv)
    if not 1 <= args.pairs <= 12:
        p.error('--pairs is from 1 to 12')
    rng = random.Random(args.seed)
    files = refused = distances = bad = 0
    why = collections.Counter()
    worst = 0.0
    for path in files_of(args.paths):
        result, reason = check(path, args.pairs, rng)
        files += 1
        if result is None:
            refused += 1
            why[reason] += 1
            continue
        count, w, other = result
        distances += count
        worst = max(worst, w)
        if other:
            bad += 1
            print(os.path.basename(path), '; '.join(sorted(set(other))))
    print('%d files, %d read and compared, %d refused or without a pair; %d distances, the largest difference %.7f A (tolerance %.6f); '
          '%d files with a difference' % (files, files - refused, refused, distances, worst, TOLERANCE, bad))
    for reason, n in why.most_common():
        print('  not compared: %s: %d' % (reason, n))
    return 0 if bad == 0 else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
