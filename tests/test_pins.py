"""
The constants as I wrote them, and the places where a constant decides between two results, tried at the place itself: a stick
at exactly the longest and the shortest distance that the rule allows, a figure of exactly the most atoms that it may draw, a
plane that is just thick enough, an axis that is just long enough. A constant that is changed has to be changed here too.
"""
import math
import unittest

import distance_figure as df
from distance_figure import render, rules, structure, view
from distance_figure.errors import Refusal

from . import fixture_list as fl, helpers, synth

AXIS = ['C:601:HEM:NA', 'C:601:HEM:NC']
FE_NB = ['C:601:HEM:FE', 'C:601:HEM:NB']


class Constants(unittest.TestCase):
    def test_the_limits(self):
        self.assertEqual(rules.LIMITS, {'max_measures': 12, 'max_show': 24, 'max_plane_atoms': 8, 'max_metrics': 6, 'max_title': 80,
                                        'max_drawn_atoms': 1000})

    def test_the_canvas(self):
        self.assertEqual(rules.CANVAS, {'width': 760, 'figure_height': 440, 'margin': 46, 'title_height': 30, 'row_gap': 9,
                                        'line_height': 14, 'wrap': 100, 'font_size': 11, 'label_size': 10, 'max_scale': 60.0,
                                        'radius_factor': 0.35, 'min_radius': 1.5, 'stick_width': 3.0, 'measure_width': 2.0,
                                        'label_offset': 14.0})

    def test_the_rule_of_the_view(self):
        self.assertEqual(rules.VIEW, {'min_axis': 0.5, 'eigen_gap': 0.01, 'tie': 0.01, 'plane_spread': 0.1, 'matrix_decimals': 9})

    def test_the_rule_of_the_sticks_and_the_decimals(self):
        self.assertEqual(rules.STICK, {'tolerance': 0.4, 'minimum': 0.5})
        self.assertEqual(rules.SVG_DECIMALS, 2)

    def test_the_choices(self):
        self.assertEqual((rules.ALTLOCS, rules.SOURCES, rules.THEMES, rules.HYDROGEN), (('refuse', 'first'), ('file', 'predicted'), ('light', 'dark'), ('H', 'D')))

    def test_the_covalent_radii_are_those_of_the_paper(self):
        # Cordero, Gomez, Platero, Alvarez et al., Dalton Trans 2008:2832-2838, Table 2, the low spin value for Fe, Mn and Co
        cordero = {'H': 0.31, 'D': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'P': 1.07, 'S': 1.05, 'CL': 1.02, 'BR': 1.20, 'I': 1.39,
                   'SE': 1.20, 'FE': 1.32, 'ZN': 1.22, 'MG': 1.41, 'CA': 1.76, 'MN': 1.39, 'CU': 1.32, 'CO': 1.26, 'NI': 1.24, 'NA': 1.66,
                   'K': 2.03}
        self.assertEqual({k: v[0] for k, v in rules.ELEMENTS.items()}, cordero)

    def test_the_colours(self):
        self.assertEqual(rules.PALETTE, {
            'light': {'background': '#ffffff', 'text': '#1a1a1a', 'muted': '#4d4d4d', 'measure': '#c2185b', 'stick': '#8a949b', 'outline': '#ffffff'},
            'dark': {'background': '#14171a', 'text': '#e8eaed', 'muted': '#a8aeb5', 'measure': '#ff6fa3', 'stick': '#7d878f', 'outline': '#14171a'}})
        self.assertEqual(rules.ELEMENTS['FE'][1:], ('#c0561d', '#f08a52'))
        self.assertEqual(rules.ELEMENTS['N'][1:], ('#2f6fdb', '#6ea0ff'))
        self.assertEqual(rules.ELEMENTS['C'][1:], ('#6d7a82', '#aab4ba'))
        self.assertEqual(rules.ELEMENTS['O'][1:], ('#d64541', '#ff7a73'))
        self.assertEqual(rules.ELEMENTS['S'][1:], ('#d9b81c', '#f2d44c'))


def sticks(first, second, distance, shown=None):
    """The sticks of the residue E:701:TST whose two atoms are at the distance given, drawn beside the heme-like group."""
    a = synth.Atom('HETATM', first[0], first[1], 'TST', 'E', 701, [6.0, 6.0, 3.0])
    b = synth.Atom('HETATM', second[0], second[1], 'TST', 'E', 701, [6.0, 6.0, round(3.0 + distance, 3)])
    measure = [FE_NB]
    if first[1] in ('H', 'D') or second[1] in ('H', 'D'):
        measure.append(['E:701:TST:%s' % first[0], 'E:701:TST:%s' % second[0]])
    report, svg = helpers.drawn(synth.cif_text(synth.heme() + [a, b]), measure=measure, axis=AXIS, show=['E:701:TST'])
    ids = [x['id'] for x in report['scene']['atoms']]
    return [(ids[i], ids[j]) for i, j in report['scene']['sticks'] if ids[i].startswith('E:')]


class Sticks(unittest.TestCase):
    def test_carbon_and_nitrogen_at_the_longest_distance_and_a_thousandth_more(self):
        # 0.76 + 0.71 + 0.4 = 1.87
        self.assertEqual(sticks(('C1', 'C'), ('N1', 'N'), 1.870), [('E:701:TST:C1', 'E:701:TST:N1')])
        self.assertEqual(sticks(('C1', 'C'), ('N1', 'N'), 1.871), [])

    def test_iron_and_nitrogen_at_the_longest_distance(self):
        # 1.32 + 0.71 + 0.4 = 2.43
        self.assertEqual(len(sticks(('FE1', 'FE'), ('N1', 'N'), 2.430)), 1)
        self.assertEqual(sticks(('FE1', 'FE'), ('N1', 'N'), 2.431), [])

    def test_carbon_and_sulfur_at_the_longest_distance(self):
        # 0.76 + 1.05 + 0.4 = 2.21
        self.assertEqual(len(sticks(('C1', 'C'), ('S1', 'S'), 2.210)), 1)
        self.assertEqual(sticks(('C1', 'C'), ('S1', 'S'), 2.211), [])

    def test_carbon_and_oxygen_at_the_longest_distance(self):
        # 0.76 + 0.66 + 0.4 = 1.82
        self.assertEqual(len(sticks(('C1', 'C'), ('O1', 'O'), 1.820)), 1)
        self.assertEqual(sticks(('C1', 'C'), ('O1', 'O'), 1.821), [])

    def test_a_hydrogen_at_the_shortest_distance_and_a_thousandth_less(self):
        self.assertEqual(len(sticks(('C1', 'C'), ('H1', 'H'), 0.500)), 1)
        self.assertEqual(sticks(('C1', 'C'), ('H1', 'H'), 0.499), [])

    def test_deuterium_is_a_hydrogen(self):
        self.assertEqual(len(sticks(('C1', 'C'), ('D1', 'D'), 0.500)), 1)

    def test_atoms_of_two_residues_are_never_joined(self):
        a = synth.Atom('HETATM', 'C1', 'C', 'TST', 'E', 701, [6.0, 6.0, 3.0])
        b = synth.Atom('HETATM', 'N1', 'N', 'TUV', 'E', 702, [6.0, 6.0, 4.5])
        report, svg = helpers.drawn(synth.cif_text(synth.heme() + [a, b]), measure=[FE_NB], axis=AXIS, show=['E:701:TST', 'E:702:TUV'])
        ids = [x['id'] for x in report['scene']['atoms']]
        self.assertEqual([p for p in report['scene']['sticks'] if ids[p[0]].startswith('E:')], [])


def residue_of(n):
    big = [synth.Atom('HETATM', 'C%d' % i, 'C', 'BIG', 'D', 700, [3.0 * (i % 10) + 20.0, 3.0 * ((i // 10) % 10), 3.0 * (i // 100)])
           for i in range(1, n + 1)]
    return synth.cif_text(synth.heme() + big).encode('ascii')


class Limits(unittest.TestCase):
    def test_exactly_the_most_atoms_that_may_be_drawn(self):
        report, svg = df.make(residue_of(983), measure=[FE_NB], axis=AXIS, show=['D:700:BIG'])
        self.assertEqual(report['verdict'], 'drawn', report['problems'])
        self.assertEqual(report['counts']['atoms_drawn'], 1000)

    def test_one_atom_more_is_refused_with_the_count(self):
        report, svg = df.make(residue_of(984), measure=[FE_NB], axis=AXIS, show=['D:700:BIG'])
        self.assertEqual(report['problems'][0]['code'], 'too-many-atoms')
        self.assertEqual((report['problems'][0]['atoms'], report['problems'][0]['limit']), (1001, 1000))


class Plane(unittest.TestCase):
    """Three points 5 A apart along one line, the third moved off the line by d: the spread across is sqrt(3 * variance)."""

    @staticmethod
    def spread(d):
        pts = [(0.0, 0.0, 0.0), (5.0, 0.0, 0.0), (2.5, d, 0.0)]
        values, vectors = view.eigen(view.spread(pts, view.centroid(pts)))
        return math.sqrt(3 * values[1])

    def test_the_spreads_of_the_two_planes_are_either_side_of_the_rule(self):
        self.assertAlmostEqual(self.spread(0.05), 0.0408248, 6)
        self.assertAlmostEqual(self.spread(0.15), 0.1224745, 6)

    def test_a_plane_thinner_than_the_rule_is_refused(self):
        with self.assertRaises(Refusal) as r:
            view.plane_normal([(0.0, 0.0, 0.0), (5.0, 0.0, 0.0), (2.5, 0.05, 0.0)])
        self.assertEqual(r.exception.code, 'plane-bad')

    def test_a_plane_thicker_than_the_rule_gives_its_normal(self):
        n = view.plane_normal([(0.0, 0.0, 0.0), (5.0, 0.0, 0.0), (2.5, 0.15, 0.0)])
        self.assertAlmostEqual(abs(n[2]), 1.0, 12)


class TheView(unittest.TestCase):
    def test_two_heights_that_differ_by_exactly_the_tie_are_a_tie(self):
        with self.assertRaises(Refusal):
            view._top_sign([1.0, -0.99], 'axis')
        self.assertEqual(view._top_sign([1.0, -0.98], 'axis'), 1.0)
        self.assertEqual(view._top_sign([-1.0, 0.98], 'axis'), -1.0)

    def test_an_axis_of_exactly_the_shortest_length_is_an_axis(self):
        pts = [(0.0, 0.0, 0.0), (0.5, 0.0, 0.0), (0.0, 3.0, 1.0), (1.0, 1.0, 4.0)]
        first = ((0.0, 3.0, 1.0), (1.0, 1.0, 4.0))
        (x, y, z), centre, how, fallback = view.find_view(pts, first, axis=((0.0, 0.0, 0.0), (0.5, 0.0, 0.0)))
        self.assertEqual(how, 'axis')
        self.assertEqual(z, (1.0, 0.0, 0.0))
        with self.assertRaises(Refusal):
            view.find_view(pts, first, axis=((0.0, 0.0, 0.0), (0.499, 0.0, 0.0)))

    def test_a_first_measurement_that_projects_to_exactly_the_shortest_length_sets_the_horizontal_axis(self):
        pts = [(0.0, 0.0, 0.0), (0.5, 0.0, 2.0), (3.0, 3.0, -1.0), (-2.0, 1.0, 5.0)]
        (x, y, z), centre, how, fallback = view.find_view(pts, (pts[0], pts[1]), axis=((0.0, 0.0, 0.0), (0.0, 0.0, 1.0)))
        self.assertFalse(fallback)
        self.assertEqual(x, (1.0, 0.0, 0.0))
        (x, y, z), centre, how, fallback = view.find_view(pts, ((0.0, 0.0, 0.0), (0.499, 0.0, 2.0)), axis=((0.0, 0.0, 0.0), (0.0, 0.0, 1.0)))
        self.assertTrue(fallback)

    def test_the_scene_says_how_the_horizontal_axis_was_found(self):
        text = helpers.pocket_cif()
        report, svg = helpers.drawn(text)
        self.assertEqual(report['scene']['view']['horizontal'], 'first measurement')
        report, svg = helpers.drawn(text, measure=[['C:601:HEM:FE', 'C:601:HEM:NA']], show=['A:2:ALA'])
        self.assertEqual(report['scene']['view']['horizontal'], 'largest spread')
        self.assertEqual(report['scene']['view']['axis'], 'axis')

    def test_the_matrix_is_written_with_nine_decimals(self):
        text = synth.cif_text(synth.rotate(synth.pocket(), synth.rotation(3)))
        report, svg = helpers.drawn(text, show=['A:2:ALA'])
        flat = [v for row in report['scene']['view']['matrix'] for v in row] + report['scene']['view']['centre']
        self.assertTrue(all(v == round(v, 9) for v in flat))
        self.assertTrue(any(v != round(v, 8) for v in flat))

    def test_the_scale_of_the_base_figure(self):
        report, svg = helpers.drawn(helpers.pocket_cif())
        s = report['scene']['view']['scale']
        self.assertEqual(s, round(s, 6))
        self.assertEqual(s, 54.171856)

    def extents(self, atoms, **kw):
        import xml.etree.ElementTree as ET
        report, svg = helpers.drawn(synth.cif_text(atoms), **kw)
        circles = [(float(e.get('cx')), float(e.get('cy')), float(e.get('r'))) for e in ET.fromstring(svg).iter('{http://www.w3.org/2000/svg}circle')]
        return (max(x + r for x, y, r in circles) - min(x - r for x, y, r in circles),
                max(y + r for x, y, r in circles) - min(y - r for x, y, r in circles), report['scene']['view']['scale'])

    def test_the_atoms_do_not_leave_the_room(self):
        c = rules.CANVAS
        room_x = c['width'] - 2 * c['margin']
        room_y = c['figure_height'] - 2 * c['margin']
        wide = [synth.Atom('HETATM', 'C1', 'C', 'TST', 'E', 701, [6.0, 0.0, -15.0]), synth.Atom('HETATM', 'N1', 'N', 'TST', 'E', 701, [6.0, 0.0, 15.0])]
        tall = [synth.Atom('HETATM', 'C1', 'C', 'TST', 'E', 701, [6.0, 0.0, -15.0]), synth.Atom('HETATM', 'N1', 'N', 'TST', 'E', 701, [6.0, 0.0, 15.0])]
        axis = ['C:601:HEM:NA', 'C:601:HEM:NC']
        for atoms, measure in ((synth.pocket(), None), (synth.heme() + wide, [['E:701:TST:C1', 'E:701:TST:N1']]),
                               (synth.heme() + tall, [['C:601:HEM:FE', 'C:601:HEM:NB']])):
            kw = {'axis': axis, 'show': ['E:701:TST'] if measure else []}
            if measure:
                kw['measure'] = measure
            width, height, scale = self.extents(atoms, **kw)
            self.assertLessEqual(width, room_x + 0.05)
            self.assertLessEqual(height, room_y + 0.05)
            self.assertLess(scale, c['max_scale'])

    def test_the_wide_scene_is_limited_by_its_width_and_the_tall_one_by_its_height(self):
        c = rules.CANVAS
        wide = [synth.Atom('HETATM', 'C1', 'C', 'TST', 'E', 701, [6.0, 0.0, -15.0]), synth.Atom('HETATM', 'N1', 'N', 'TST', 'E', 701, [6.0, 0.0, 15.0])]
        tall = [synth.Atom('HETATM', 'C1', 'C', 'TST', 'E', 701, [6.0, 0.0, -15.0]), synth.Atom('HETATM', 'N1', 'N', 'TST', 'E', 701, [6.0, 0.0, 15.0])]
        axis = ['C:601:HEM:NA', 'C:601:HEM:NC']
        width, height, scale = self.extents(synth.heme() + wide, axis=axis, show=['E:701:TST'], measure=[['E:701:TST:C1', 'E:701:TST:N1']])
        self.assertGreater(width, 0.9 * (c['width'] - 2 * c['margin']))
        width, height, scale = self.extents(synth.heme() + tall, axis=axis, show=['E:701:TST'], measure=[['C:601:HEM:FE', 'C:601:HEM:NB']])
        self.assertGreater(height, 0.9 * (c['figure_height'] - 2 * c['margin']))


class Digits(unittest.TestCase):
    def test_a_model_of_zeros_has_the_step_of_the_format(self):
        class P:
            x = y = z = 0
        self.assertEqual(structure.coordinate_step([P()]), 1000)
        self.assertEqual(structure.coordinate_step([]), 1000)


if __name__ == '__main__':
    unittest.main()
