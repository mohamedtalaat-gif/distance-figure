"""The distance: closed forms, exact rounding, the rounding bound, and every pair of a made-up complex against math.dist."""
import collections
import math
import random
import unittest

import distance_figure as df
from distance_figure import scene, structure

from . import helpers, synth

P = collections.namedtuple('P', 'x y z')


def one(text, a, b, **kw):
    chosen = helpers.pairs_of(text.encode('ascii'), [[a, b]], **kw)
    return chosen['measurements'][0]


def two_atoms(dx, decimals=3, dy=0.0, dz=0.0):
    atoms = [synth.Atom('HETATM', 'FE', 'FE', 'HEM', 'C', 601, [0.0, 0.0, 0.0]),
             synth.Atom('HETATM', 'N1', 'N', 'LIG', 'D', 602, [dx, dy, dz])]
    return synth.cif_text(atoms, decimals=decimals)


PAIRS = 20000


def random_pairs():
    """
    The largest difference, over 20000 pairs of random points (seed 1) whose coordinates are written to three decimals,
    between the printed distance and the distance of the points before they were rounded.
    """
    rng = random.Random(1)
    worst = 0.0
    for _ in range(PAIRS):
        a = [rng.uniform(-30, 30) for _ in range(3)]
        b = [rng.uniform(-30, 30) for _ in range(3)]
        ra = P(*[round(v * 1000) * 1000 for v in a])
        rb = P(*[round(v * 1000) * 1000 for v in b])
        worst = max(worst, abs(scene.distance_milli(ra, rb) / 1000.0 - math.dist(a, b)))
    return worst


class ClosedForms(unittest.TestCase):
    def setUp(self):
        self.pocket = helpers.pocket_cif()

    def test_iron_to_the_ligand_nitrogen(self):
        self.assertEqual(one(self.pocket, 'C:601:HEM:FE', 'D:602:LIG:N1')['distance_milli'], 2184)   # sqrt(0.6^2 + 2.1^2)

    def test_iron_to_a_heme_nitrogen(self):
        self.assertEqual(one(self.pocket, 'C:601:HEM:FE', 'C:601:HEM:NA')['distance_milli'], 2030)

    def test_iron_to_the_cysteine_sulfur(self):
        self.assertEqual(one(self.pocket, 'C:601:HEM:FE', 'A:1:CYS:SG')['distance_milli'], 2300)

    def test_a_bond_of_the_ligand(self):
        self.assertEqual(one(self.pocket, 'D:602:LIG:N1', 'D:602:LIG:C2')['distance_milli'], 1360)   # sqrt(1.1^2 + 0.8^2)

    def test_the_ligand_nitrogen_to_the_ligand_oxygen(self):
        self.assertEqual(one(self.pocket, 'D:602:LIG:N1', 'D:602:LIG:O6')['distance_milli'], 3578)   # sqrt(12.8) = 3.5777

    def test_the_sulfur_to_the_nitrogen(self):
        self.assertEqual(one(self.pocket, 'A:1:CYS:SG', 'D:602:LIG:N1')['distance_milli'], 4441)

    def test_the_order_of_the_two_atoms_does_not_matter(self):
        a = one(self.pocket, 'C:601:HEM:FE', 'D:602:LIG:N1')
        b = one(self.pocket, 'D:602:LIG:N1', 'C:601:HEM:FE')
        self.assertEqual(a['distance_milli'], b['distance_milli'])

    def test_a_three_four_five_triangle(self):
        self.assertEqual(one(two_atoms(3.0, dy=4.0), 'C:601:HEM:FE', 'D:602:LIG:N1')['distance_milli'], 5000)

    def test_the_diagonal_of_a_unit_cube(self):
        self.assertEqual(one(two_atoms(1.0, dy=1.0, dz=1.0), 'C:601:HEM:FE', 'D:602:LIG:N1')['distance_milli'], 1732)

    def test_a_long_distance_is_exact(self):
        m = one(two_atoms(9999.999, dy=-9999.999, dz=9999.999), 'C:601:HEM:FE', 'D:602:LIG:N1')
        d2 = 3 * 9999999000 ** 2
        self.assertEqual(m['distance_milli'], (math.isqrt(d2) + 500) // 1000)
        import decimal
        decimal.getcontext().prec = 60
        exact = decimal.Decimal(3).sqrt() * decimal.Decimal('9999.999') * 1000
        self.assertEqual(m['distance_milli'], int(exact + decimal.Decimal('0.5')))


class Rounding(unittest.TestCase):
    """The last printed place is rounded half up on exact integers, not on a float."""

    def test_half_goes_up(self):
        for dx, want in ((2.0004, 2000), (2.0005, 2001), (2.0006, 2001), (2.0015, 2002), (0.9995, 1000), (0.9994, 999)):
            m = one(two_atoms(dx, decimals=4), 'C:601:HEM:FE', 'D:602:LIG:N1')
            self.assertEqual(m['distance_milli'], want, dx)

    def test_a_float_would_get_one_of_these_wrong(self):
        # 1.0005 is not exactly representable; the file holds the digits and the tool uses them as integers
        m = one(two_atoms(1.0005, decimals=4), 'C:601:HEM:FE', 'D:602:LIG:N1')
        self.assertEqual(m['distance_milli'], 1001)
        self.assertNotEqual(round(1.0005 * 1000), 1001 + 1)

    def test_negative_directions_give_the_same_distance(self):
        a = one(two_atoms(2.0005, decimals=4), 'C:601:HEM:FE', 'D:602:LIG:N1')
        b = one(two_atoms(-2.0005, decimals=4), 'C:601:HEM:FE', 'D:602:LIG:N1')
        self.assertEqual(a['distance_milli'], b['distance_milli'])

    def test_the_square_root_is_the_floor_of_the_exact_root(self):
        rng = random.Random(8)
        for _ in range(500):
            a = P(*[rng.randrange(-60 * 10 ** 6, 60 * 10 ** 6) // 1000 * 1000 for _ in range(3)])
            b = P(*[rng.randrange(-60 * 10 ** 6, 60 * 10 ** 6) // 1000 * 1000 for _ in range(3)])
            d2 = sum((p - q) ** 2 for p, q in zip(a, b))
            r = math.isqrt(d2)
            self.assertLessEqual(r * r, d2)
            self.assertGreater((r + 1) ** 2, d2)
            self.assertEqual(scene.distance_milli(a, b), (r + 500) // 1000)

    def test_the_milli_function_rounds_half_up(self):
        self.assertEqual(scene.milli(499), 0)
        self.assertEqual(scene.milli(500), 1)
        self.assertEqual(scene.milli(1500), 2)
        self.assertEqual(scene.milli(-500), 0)
        self.assertEqual(scene.milli(-501), -1)
        self.assertEqual(scene.milli(2000), 2)


class Bound(unittest.TestCase):
    def test_the_bound_function(self):
        self.assertEqual([structure.bound_milli(s) for s in (1, 10, 100, 1000, 10000, 100000, 10 ** 6)], [1, 1, 1, 3, 18, 174, 1733])

    def test_the_bound_of_a_file_with_three_decimals(self):
        m = one(helpers.pocket_cif(), 'C:601:HEM:FE', 'D:602:LIG:N1')
        self.assertEqual(m['bound_milli'], 3)

    def test_the_bound_of_a_file_with_one_decimal(self):
        data = helpers.fixture('valid/coarse.cif').decode('ascii')
        self.assertEqual(one(data, 'C:601:HEM:FE', 'D:602:LIG:N1')['bound_milli'], 174)

    def test_the_bound_of_a_file_with_four_decimals(self):
        self.assertEqual(one(two_atoms(2.0005, decimals=4), 'C:601:HEM:FE', 'D:602:LIG:N1')['bound_milli'], 1)

    def test_the_step_of_the_written_coordinates(self):
        steps = {}
        for name, text in (('three', helpers.pocket_cif()), ('four', two_atoms(2.0005, decimals=4)),
                           ('one', helpers.fixture('valid/coarse.cif').decode('ascii'))):
            report, models, lines, kind = structure.read(text.encode('ascii'), None, None)
            steps[name] = structure.coordinate_step(models[0])
        self.assertEqual(steps, {'three': 1000, 'four': 100, 'one': 100000})

    def test_a_model_of_zeros_has_the_step_of_the_format(self):
        atoms = [synth.Atom('HETATM', 'FE', 'FE', 'HEM', 'C', 601, [0.0, 0.0, 0.0]),
                 synth.Atom('HETATM', 'N1', 'N', 'LIG', 'D', 602, [0.0, 0.0, 5.0])]
        report, models, lines, kind = structure.read(synth.cif_text(atoms).encode('ascii'), None, None)
        self.assertEqual(structure.coordinate_step(models[0]), 10 ** 6)

    def test_the_bound_holds_for_random_points_and_is_not_far_from_what_happens(self):
        worst = random_pairs()
        self.assertLessEqual(worst, structure.bound_milli(1000) / 1000.0)
        self.assertGreater(worst, 0.0012)


class EveryPair(unittest.TestCase):
    def test_every_pair_of_the_pocket_against_math_dist(self):
        atoms = synth.pocket()
        text = synth.cif_text(atoms).encode('ascii')
        ids = {}
        for a in atoms:
            ids['%s:%d:%s:%s' % (a.chain, a.seq, a.res, a.name)] = a
        keys = sorted(ids)
        self.assertGreater(len(keys), 50)
        pairs = [[keys[i], keys[j]] for i in range(len(keys)) for j in range(i + 1, len(keys))]
        self.assertEqual(len(pairs), len(keys) * (len(keys) - 1) // 2)
        count = 0
        for start in range(0, len(pairs), 12):
            chunk = pairs[start:start + 12]
            chosen = helpers.pairs_of(text, chunk)
            for (a, b), m in zip(chunk, chosen['measurements']):
                want = math.dist(ids[a].xyz, ids[b].xyz)
                self.assertLessEqual(abs(m['distance_milli'] / 1000.0 - want), 0.0005 + 1e-9, (a, b))
                count += 1
        self.assertEqual(count, len(pairs))


class InTheReport(unittest.TestCase):
    def test_the_report_carries_the_distance_and_the_bound(self):
        report, svg = helpers.drawn(helpers.pocket_cif())
        m = report['measurements'][0]
        self.assertEqual((m['a'], m['b']), ('C:601:HEM:FE', 'D:602:LIG:N1'))
        self.assertEqual(m['distance'], 2.184)
        self.assertEqual(m['rounding_bound'], 0.003)
        self.assertEqual(m['n'], 1)

    def test_several_measurements_are_numbered_in_the_order_given(self):
        report, svg = helpers.drawn(helpers.pocket_cif(), measure=[['C:601:HEM:FE', 'D:602:LIG:N1'], ['C:601:HEM:FE', 'C:601:HEM:NA'],
                                                                    ['A:1:CYS:SG', 'C:601:HEM:FE']])
        self.assertEqual([m['n'] for m in report['measurements']], [1, 2, 3])
        self.assertEqual([m['distance'] for m in report['measurements']], [2.184, 2.03, 2.3])

    def test_the_distance_is_independent_of_the_view_options(self):
        text = helpers.pocket_cif()
        a, _ = helpers.drawn(text)
        b, _ = helpers.drawn(text, axis=[], plane=['C:601:HEM:NA', 'C:601:HEM:NB', 'C:601:HEM:NC', 'C:601:HEM:ND'], show=['A:2:ALA'])
        self.assertEqual(a['measurements'][0]['distance'], b['measurements'][0]['distance'])


if __name__ == '__main__':
    unittest.main()
