"""
Budgets of time, memory and size. On my Mac the public entry of 3529 atoms takes about 0.09 s and its figure is 32 KB,
a made-up structure of 12,660 atoms with one measurement takes about 0.23 s and 21 MB, and a residue of 983 atoms that
is drawn whole takes about 0.15 s, 2.5 MB and a figure of 213 KB. The budgets are far above that, so that a slower test
machine passes and a change that makes the tool several times heavier does not.
"""
import time
import tracemalloc
import unittest

import distance_figure as df
from distance_figure import rules

from . import helpers, synth

HEME_AXIS = ['C:601:HEM:NA', 'C:601:HEM:NC']

# The budgets, as the README states them.
SECONDS_FIGURE = 10.0          # one figure, whatever the structure, for the sizes below
SECONDS_HOSTILE = 30.0         # all the hostile files that are drawn from, together
FIGURE_BYTES = 100 * 1024      # the figure and the report of the public entry, each
LARGE_FIGURE_BYTES = 1024 * 1024
REFUSAL_BYTES = 4096
MEMORY_LARGE = 200 * 10 ** 6   # peak, for a structure of 12,660 atoms
MEMORY_RESIDUE = 100 * 10 ** 6  # peak, for a residue of 983 atoms drawn whole
LARGE_ATOMS = 12000            # the made-up structure has more atoms than this
DRAWN_ATOMS = 1000
HOSTILE_DRAWN_FROM = 70        # at least this many hostile files are run


def whole_residue():
    atoms = [synth.Atom('HETATM', 'C%d' % i, 'C', 'BIG', 'D', 700, [3.0 * (i % 10) + 20.0, 3.0 * ((i // 10) % 10), 3.0 * (i // 100)])
             for i in range(1, 984)]
    return synth.cif_text(synth.heme() + atoms).encode()


class Time(unittest.TestCase):
    def check(self, data, budget, **options):
        start = time.perf_counter()
        report, svg = df.make(data, **options)
        spent = time.perf_counter() - start
        self.assertEqual(report['verdict'], 'drawn', report['problems'])
        self.assertLess(spent, budget)
        return report, svg

    def test_the_public_entry(self):
        report, svg = self.check(helpers.entry(), SECONDS_FIGURE, measure=[['B:601:HEM:FE', 'C:602:A1ASU:N11'], ['B:601:HEM:FE', 'B:601:HEM:NA']],
                                 axis=['B:601:HEM:NA', 'B:601:HEM:NC'], show=['C:602:A1ASU'])
        self.assertEqual(report['measurements'][0]['distance'], 2.207)

    def test_a_large_structure_with_one_measurement(self):
        data = synth.cif_text(synth.big()).encode('ascii')
        report, svg = self.check(data, SECONDS_FIGURE, measure=[['H:900:HEM:FE', 'L:950:LIG:N1']], axis=['H:900:HEM:NA', 'H:900:HEM:NC'])
        self.assertGreater(report['counts']['atoms_in_model'], LARGE_ATOMS)
        self.assertLess(report['counts']['atoms_drawn'], 100)

    def test_a_residue_of_the_largest_size_that_is_drawn(self):
        report, svg = self.check(whole_residue(), SECONDS_FIGURE, measure=[['C:601:HEM:FE', 'C:601:HEM:NB']], axis=HEME_AXIS, show=['D:700:BIG'])
        self.assertEqual(report['counts']['atoms_drawn'], DRAWN_ATOMS)

    def test_checking_a_figure_costs_about_as_much_as_making_it(self):
        data = helpers.entry()
        opts = dict(measure=[['B:601:HEM:FE', 'C:602:A1ASU:N11']], axis=['B:601:HEM:NA', 'B:601:HEM:NC'])
        report, svg = df.make(data, **opts)
        start = time.perf_counter()
        out = df.verify(svg, data)
        self.assertEqual(out['verdict'], 'verified')
        self.assertLess(time.perf_counter() - start, SECONDS_FIGURE)

    def test_the_hostile_files_are_all_refused_quickly(self):
        start = time.perf_counter()
        count = 0
        for name, case in helpers.expected().items():
            if case['mode'] == 'make':
                df.make(helpers.fixture('hostile/' + name), **case['options'])
                count += 1
        self.assertGreater(count, HOSTILE_DRAWN_FROM)
        self.assertLess(time.perf_counter() - start, SECONDS_HOSTILE)


class Size(unittest.TestCase):
    def test_the_figure_of_the_public_entry_stays_small(self):
        report, svg = df.make(helpers.entry(), measure=[['B:601:HEM:FE', 'C:602:A1ASU:N11']], axis=['B:601:HEM:NA', 'B:601:HEM:NC'], show=['C:602:A1ASU'])
        self.assertLess(len(svg), FIGURE_BYTES)
        self.assertLess(len(df.canonical(report)), FIGURE_BYTES)

    def test_the_figure_of_the_largest_residue_stays_under_a_megabyte(self):
        report, svg = df.make(whole_residue(), measure=[['C:601:HEM:FE', 'C:601:HEM:NB']], axis=HEME_AXIS, show=['D:700:BIG'])
        self.assertLess(len(svg), LARGE_FIGURE_BYTES)

    def test_a_refusal_is_small(self):
        report, svg = df.make(b'hello', **helpers.options())
        self.assertLess(len(df.canonical(report)), REFUSAL_BYTES)

    def test_the_memory_of_a_large_structure(self):
        data = synth.cif_text(synth.big()).encode('ascii')
        tracemalloc.start()
        try:
            report, svg = df.make(data, measure=[['H:900:HEM:FE', 'L:950:LIG:N1']], axis=['H:900:HEM:NA', 'H:900:HEM:NC'])
            _, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        self.assertEqual(report['verdict'], 'drawn')
        self.assertLess(peak, MEMORY_LARGE)

    def test_the_memory_of_the_largest_residue(self):
        data = whole_residue()
        tracemalloc.start()
        try:
            report, svg = df.make(data, measure=[['C:601:HEM:FE', 'C:601:HEM:NB']], axis=HEME_AXIS, show=['D:700:BIG'])
            _, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        self.assertEqual(report['verdict'], 'drawn')
        self.assertLess(peak, MEMORY_RESIDUE)


if __name__ == '__main__':
    unittest.main()
