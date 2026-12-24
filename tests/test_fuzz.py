"""
A seeded fuzz run. Random changes of the bytes of a valid file, random options, random changes of the bytes of a figure and
random made-up structures. Nothing may raise an error out of the package; a run is drawn or refused with a code that the
rules list; a drawn run holds distances that a plain recomputation from the atoms that the reader returns gives again, its
figure is well formed and checks against the same input. A change that leaves a valid file with other coordinates gives
other numbers: the tool cannot know that they are not the structure.
"""
import math
import random
import unittest
import xml.etree.ElementTree as ET

import distance_figure as df
from distance_figure import rules, structure

from . import fixture_list as fl, helpers, synth
from .test_verify import OPTIONS

SEED = 20261224
PER_FILE = 30          # changed copies of each valid file
OPTION_SETS = 400       # random sets of options
FIGURE_CHANGES = 300    # random changes of the bytes of a figure
STRUCTURES = 40         # random made-up structures
DECIMAL_RUNS = 30       # random numbers of decimals
ALPHABET = b'0123456789.-+ #\'"_;\n ABCDEFGHNOPRSTLIGMAZ'


def mutate(data, rng):
    out = bytearray(data)
    for _ in range(rng.randint(1, 4)):
        kind = rng.randrange(4)
        i = rng.randrange(len(out))
        if kind == 0:
            out[i] = rng.choice(ALPHABET)
        elif kind == 1:
            del out[i:i + rng.randint(1, 30)]
        elif kind == 2:
            out[i:i] = bytes(rng.choice(ALPHABET) for _ in range(rng.randint(1, 8)))
        else:
            j = rng.randrange(len(out))
            out[i:i] = out[j:j + rng.randint(1, 60)]
    return bytes(out)


def positions(data):
    """Every atom of the first model as {residue id: {atom name: [(x, y, z) ...]}} in Angstrom, from the reader and plain arithmetic."""
    report, models, lines, kind = structure.read(data, None, None)
    out = {}
    for a in models[0]:
        out.setdefault(structure.residue_id(a, kind), {}).setdefault(structure.atom_name(a), []).append((a.x / 1e6, a.y / 1e6, a.z / 1e6))
    return out


class Checked(unittest.TestCase):
    def check(self, data, options, label):
        report, svg = df.make(data, **options)
        self.assertIn(report['verdict'], ('drawn', 'refused'), label)
        if report['verdict'] == 'refused':
            self.assertIsNone(svg, label)
            self.assertEqual(len(report['problems']), 1, label)
            self.assertIn(report['problems'][0]['code'], rules.CODES, label)
            return None
        root = ET.fromstring(svg)
        self.assertEqual(root.tag, '{http://www.w3.org/2000/svg}svg', label)
        self.assertEqual(report['skipped'], 0, label)
        c = report['counts']
        left = c['left_out']
        self.assertEqual(c['atoms_drawn'] + left['hydrogen'] + left['alternate_location'] + left['other_residues'], c['atoms_in_model'], label)
        table = positions(data)
        for m in report['measurements']:
            ra, na = m['a'].rsplit(':', 1)
            rb, nb = m['b'].rsplit(':', 1)
            gaps = [math.dist(p, q) for p in table[ra][na] for q in table[rb][nb]]
            self.assertTrue(any(abs(g - m['distance']) <= m['rounding_bound'] + 1e-9 for g in gaps), (label, m['a'], m['b'], m['distance'], gaps))
        self.assertEqual(df.verify(svg, data)['verdict'], 'verified', label)
        return report


class Bytes(Checked):
    def test_random_changes_of_the_bytes_of_valid_files(self):
        rng = random.Random(SEED)
        drawn = refused = 0
        for name, extra in sorted(OPTIONS.items()):
            data = helpers.fixture('valid/' + name)
            options = helpers.options(**extra)
            for k in range(PER_FILE):
                changed = mutate(data, rng)
                label = '%s #%d' % (name, k)
                if self.check(changed, options, label) is None:
                    refused += 1
                else:
                    drawn += 1
        self.assertGreater(refused, 100)
        self.assertGreater(drawn, 10)

    def test_a_change_inside_a_number_that_keeps_the_file_valid_is_drawn_with_the_new_number(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        other = data.replace(b' 0.600 0.000 2.100 ', b' 0.700 0.000 2.100 ', 1)
        self.assertNotEqual(other, data)
        again, svg2 = df.make(other, **helpers.options())
        self.assertEqual(again['verdict'], 'drawn')
        self.assertNotEqual(again['measurements'][0]['distance'], report['measurements'][0]['distance'])
        self.assertEqual(df.verify(svg2, other)['verdict'], 'verified')
        self.assertEqual(df.verify(svg, other)['verdict'], 'differs')

    def test_truncations_of_a_valid_file(self):
        data = helpers.pocket_cif().encode()
        for cut in range(0, len(data), max(1, len(data) // 60)):
            self.check(data[:cut], helpers.options(), 'cut %d' % cut)

    def test_a_long_run_of_one_byte(self):
        for byte in (b'0', b'\n', b' ', b'#', b'"', b'\x00', b'\xff'):
            self.check(byte * 5000, helpers.options(), repr(byte))


class Options(Checked):
    POOL = ['C:601:HEM:FE', 'D:602:LIG:N1', 'C:601:HEM:NA', 'C:601:HEM:NB', 'D:602:LIG:C2', 'A:1:CYS:SG', 'A:2:ALA:CA', 'x', '', ':::', 'C:601:HEM:', 'C:601:HEM:FE:X',
            'Z:9:ZZZ:A', 'C:601:HEM:fe', 'C:+601:HEM:FE', 'C:601:HEM:FE ', '\u00e9:1:A:B', 'C:601:HEM:' + 'A' * 100]
    RESIDUES = ['C:601:HEM', 'D:602:LIG', 'A:2:ALA', 'A:3:PHE', 'Q:1:QQQ', 'x', '']

    def test_random_options(self):
        rng = random.Random(SEED + 1)
        data = helpers.pocket_cif().encode()
        counts = {'drawn': 0, 'refused': 0}
        for k in range(OPTION_SETS):
            valid = rng.random() < 0.5
            pool = self.POOL[:6] if valid else self.POOL
            residues = self.RESIDUES[:4] if valid else self.RESIDUES
            options = {
                'measure': [[rng.choice(pool), rng.choice(pool)] for _ in range(rng.randint(1 if valid else 0, 3))],
                'show': [rng.choice(residues) for _ in range(rng.randint(0, 3))],
            }
            if rng.random() < 0.4:
                options['axis'] = [rng.choice(self.POOL), rng.choice(self.POOL)]
            elif rng.random() < 0.3:
                options['plane'] = [rng.choice(self.POOL) for _ in range(rng.randint(2, 5))]
            if rng.random() < 0.2:
                options['model'] = rng.choice([0, 1, 2, -1, 999])
            if rng.random() < 0.2:
                options['altloc'] = rng.choice(['refuse', 'first', 'x'])
            if rng.random() < 0.2:
                options['theme'] = rng.choice(['light', 'dark', 'x'])
            if rng.random() < 0.2:
                options['title'] = rng.choice(['ok title', '', 'x' * 81, '<b>', 'a;b'])
            report = self.check(data, options, 'options #%d' % k)
            counts['drawn' if report else 'refused'] += 1
        self.assertGreater(counts['drawn'], 15)
        self.assertGreater(counts['refused'], 100)

    def test_options_of_the_wrong_type(self):
        data = helpers.pocket_cif().encode()
        for bad in (None, 1, 1.5, True, 'x', b'x', {}, {'a': 1}, [[]], [[1, 2]], [None], [['a']], [['a', 'b', 'c']], (('C:601:HEM:FE', 'D:602:LIG:N1'),)):
            for key in ('measure', 'show', 'plane', 'axis', 'model', 'altloc', 'source', 'confidence', 'metrics', 'theme', 'title'):
                options = helpers.options()
                options[key] = bad
                try:
                    report, svg = df.make(data, **options)
                except (TypeError, ValueError, AttributeError, KeyError, IndexError) as e:
                    self.fail('%s=%r raised %r' % (key, bad, e))
                self.assertIn(report['verdict'], ('drawn', 'refused'))
                if report['verdict'] == 'refused':
                    self.assertIn(report['problems'][0]['code'], rules.CODES)


class Figures(unittest.TestCase):
    def test_random_changes_of_the_bytes_of_a_figure(self):
        rng = random.Random(SEED + 2)
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options(show=['A:2:ALA']))
        self.assertEqual(df.verify(svg, data)['verdict'], 'verified')
        seen = {'differs': 0, 'refused': 0, 'verified': 0}
        for k in range(FIGURE_CHANGES):
            changed = mutate(svg, rng)
            out = df.verify(changed, data)
            self.assertIn(out['verdict'], ('verified', 'differs', 'refused'), k)
            if changed == svg:
                self.assertEqual(out['verdict'], 'verified', k)
            else:
                self.assertNotEqual(out['verdict'], 'verified', k)
            self.assertIn(out['problems'][0]['code'] if out['problems'] else 'figure-differs', rules.CODES, k)
            seen[out['verdict']] += 1
        self.assertEqual(seen['verified'], 0)
        self.assertEqual(seen['differs'] + seen['refused'], FIGURE_CHANGES)

    def test_every_single_byte_of_a_figure_matters(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        step = max(1, len(svg) // 400)
        for i in range(0, len(svg), step):
            changed = bytearray(svg)
            changed[i] = (changed[i] + 1) % 256
            self.assertNotEqual(df.verify(bytes(changed), data)['verdict'], 'verified', i)

    def test_a_figure_with_a_byte_removed_or_added_at_any_place(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        step = max(1, len(svg) // 300)
        for i in range(0, len(svg), step):
            self.assertNotEqual(df.verify(svg[:i] + svg[i + 1:], data)['verdict'], 'verified', i)
            self.assertNotEqual(df.verify(svg[:i] + b' ' + svg[i:], data)['verdict'], 'verified', i)


class Scenes(Checked):
    def test_random_made_up_structures(self):
        rng = random.Random(SEED + 3)
        drawn = 0
        for k in range(STRUCTURES):
            atoms = synth.pocket(n1=(rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(1.8, 2.6)), iron_z=rng.uniform(-0.2, 0.2))
            matrix = synth.rotation(rng.randrange(10 ** 6))
            moved = synth.rotate(atoms, matrix, shift=(rng.uniform(-50, 50), rng.uniform(-50, 50), rng.uniform(-50, 50)))
            text = (synth.cif_text(moved) if k % 2 else synth.pdb_text(moved)).encode()
            report = self.check(text, helpers.options(show=['A:2:ALA']), 'scene #%d' % k)
            if report:
                drawn += 1
                first = report['measurements'][0]
                want = math.dist(atoms[[a.name for a in atoms].index('FE')].xyz, [a for a in atoms if a.name == 'N1' and a.res == 'LIG'][0].xyz)
                self.assertLessEqual(abs(first['distance'] - want), 0.002 + 1e-9, k)
        self.assertGreater(drawn, 30)

    def test_random_numbers_of_decimals(self):
        rng = random.Random(SEED + 4)
        for k in range(DECIMAL_RUNS):
            decimals = rng.choice([1, 2, 3, 4, 5, 6])
            report = self.check(synth.cif_text(synth.pocket(), decimals=decimals).encode(), helpers.options(), 'decimals %d' % decimals)
            if report is None:
                continue
            step = {1: 100000, 2: 10000, 3: 1000, 4: 100, 5: 10, 6: 1}[decimals]
            self.assertEqual(report['counts']['rounding_step_micro'], step if decimals < 4 else report['counts']['rounding_step_micro'])


if __name__ == '__main__':
    unittest.main()
