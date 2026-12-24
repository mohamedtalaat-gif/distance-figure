"""
The distances, the B-factors, the occupancies, the method and the resolution of the tool against the values that gemmi
wrote down for the same atoms of the same files (tests/reference/gemmi.json, made by scripts/make_reference_values.py).
The tolerance of a distance is half of the last printed place plus 1e-6 A, which is what rounding to three decimals leaves
when both programs read the same digits.
"""
import unittest

from distance_figure import api, structure

from . import helpers

DISTANCE_TOLERANCE = 0.0005 + 1e-6
LAST_PLACE = 0.005 + 1e-9


def largest():
    """
    (files, distances, the largest difference of a distance in A, of a B-factor, of an occupancy) between the tool and the
    values that gemmi wrote down.
    """
    ref = helpers.reference()
    worst = [0.0, 0.0, 0.0]
    count = 0
    for path, entry in sorted(ref['files'].items()):
        with open(helpers.os.path.join(helpers.HERE, '..', path), 'rb') as f:
            data = f.read()
        rows = entry['pairs']
        for i in range(0, len(rows), 12):
            chunk = rows[i:i + 12]
            chosen = helpers.pairs_of(data, [[r[0], r[1]] for r in chunk], model=entry['model'])
            for r, m in zip(chunk, chosen['measurements']):
                count += 1
                worst[0] = max(worst[0], abs(m['distance_milli'] / 1000.0 - r[2]))
                worst[1] = max(worst[1], abs(m['b_factor_a'] - r[3]), abs(m['b_factor_b'] - r[4]))
                worst[2] = max(worst[2], abs(m['occupancy_a'] - r[5]), abs(m['occupancy_b'] - r[6]))
    return (len(ref['files']), count) + tuple(worst)


class Reference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref = helpers.reference()

    def test_files_and_pairs_are_present(self):
        self.assertGreaterEqual(len(self.ref['files']), 10)
        self.assertGreaterEqual(sum(len(f['pairs']) for f in self.ref['files'].values()), 1000)

    def _each(self):
        for path, entry in sorted(self.ref['files'].items()):
            with open(helpers.os.path.join(helpers.HERE, '..', path), 'rb') as f:
                data = f.read()
            yield path, entry, data

    def test_every_distance_agrees_with_gemmi(self):
        worst = 0.0
        count = 0
        for path, entry, data in self._each():
            rows = entry['pairs']
            for i in range(0, len(rows), 12):
                chunk = rows[i:i + 12]
                chosen = helpers.pairs_of(data, [[r[0], r[1]] for r in chunk], model=entry['model'])
                for r, m in zip(chunk, chosen['measurements']):
                    ours = m['distance_milli'] / 1000.0
                    diff = abs(ours - r[2])
                    worst = max(worst, diff)
                    count += 1
                    self.assertLessEqual(diff, DISTANCE_TOLERANCE, (path, r[0], r[1], ours, r[2]))
        self.assertGreater(count, 1000)
        self.assertLess(worst, DISTANCE_TOLERANCE)

    def test_b_factors_and_occupancies_agree(self):
        for path, entry, data in self._each():
            rows = entry['pairs']
            for i in range(0, len(rows), 12):
                chunk = rows[i:i + 12]
                chosen = helpers.pairs_of(data, [[r[0], r[1]] for r in chunk], model=entry['model'])
                for r, m in zip(chunk, chosen['measurements']):
                    self.assertLessEqual(abs(m['b_factor_a'] - r[3]), LAST_PLACE, (path, r[0]))
                    self.assertLessEqual(abs(m['b_factor_b'] - r[4]), LAST_PLACE, (path, r[1]))
                    self.assertLessEqual(abs(m['occupancy_a'] - r[5]), LAST_PLACE, (path, r[0]))
                    self.assertLessEqual(abs(m['occupancy_b'] - r[6]), LAST_PLACE, (path, r[1]))

    def test_method_and_resolution_agree(self):
        for path, entry, data in self._each():
            report, models, lines, kind = structure.read(data, None, None)
            exp = structure.experiment(lines, kind)
            if entry['method'] is None:
                self.assertIsNone(exp['methods'], path)
            else:
                self.assertEqual(exp['methods'], [entry['method'].upper()], path)
            if entry['resolution'] > 0:
                self.assertAlmostEqual(float(exp['resolution']), entry['resolution'], places=6, msg=path)
            else:
                self.assertIsNone(exp['resolution'], path)

    def test_the_atoms_of_a_model_are_the_atoms_gemmi_counts(self):
        for path, entry, data in self._each():
            report, models, lines, kind = structure.read(data, None, None)
            atoms = structure.pick_model(models, entry['model'])
            kept = [a for a in atoms if a.alt in ('', entry['altloc'])]
            self.assertEqual(len(kept), entry['atoms'], path)

    def test_a_distance_of_the_entry_is_the_one_in_the_design_notes(self):
        data = helpers.entry()
        chosen = helpers.pairs_of(data, [['B:601:HEM:FE', 'C:602:A1ASU:N11']])
        self.assertEqual(chosen['measurements'][0]['distance_milli'], 2207)
        self.assertEqual(chosen['facts']['resolution'], '3.10')
        self.assertEqual(chosen['facts']['methods'], ['X-RAY DIFFRACTION'])


if __name__ == '__main__':
    unittest.main()
