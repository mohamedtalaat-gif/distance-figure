"""The figure as a file: well formed, plain, deterministic, and made from the scene alone."""
import unittest
import xml.etree.ElementTree as ET

import distance_figure as df
from distance_figure import render, rules

from . import fixture_list as fl, helpers, synth

NS = '{http://www.w3.org/2000/svg}'


def figure(text=None, **kw):
    report, svg = helpers.drawn(text or helpers.pocket_cif(), **kw)
    return report, svg


class Plain(unittest.TestCase):
    def setUp(self):
        self.report, self.svg = figure(show=['A:2:ALA'])
        self.root = ET.fromstring(self.svg)

    def test_it_is_well_formed_svg(self):
        self.assertEqual(self.root.tag, NS + 'svg')
        self.assertEqual(self.root.get('xmlns'), None)   # the namespace is in the tag
        self.assertEqual(self.root.get('role'), 'img')

    def test_it_is_ascii_and_ends_with_one_newline(self):
        self.svg.decode('ascii')
        self.assertTrue(self.svg.endswith(b'</svg>\n'))
        self.assertFalse(self.svg.endswith(b'\n\n'))
        self.assertNotIn(b'\r', self.svg)

    def test_it_holds_no_script_no_link_no_handler(self):
        text = self.svg.decode().lower()
        for word in ('<script', 'href', 'xlink', 'onload', 'onclick', 'javascript', 'foreignobject', '<image', '<use', 'url(', '@import', '<style', 'http://'.replace('http://', 'https://')):
            self.assertNotIn(word, text, word)
        self.assertEqual(text.count('http://'), 1)   # only the namespace

    def test_the_size_is_stated_twice_and_agrees(self):
        w, h = self.root.get('width'), self.root.get('height')
        self.assertEqual(self.root.get('viewBox'), '0 0 %s %s' % (w, h))
        self.assertEqual(int(w), rules.CANVAS['width'])

    def test_a_circle_for_every_drawn_atom_and_a_line_for_every_stick_and_measurement(self):
        circles = [e for e in self.root.iter(NS + 'circle')]
        lines = [e for e in self.root.iter(NS + 'line')]
        s = self.report['scene']
        self.assertEqual(len(circles), len(s['atoms']))
        self.assertEqual(len(lines), len(s['sticks']) + len(s['measurements']))

    def test_the_measurement_lines_are_dashed_and_the_sticks_are_not(self):
        dashed = [e for e in self.root.iter(NS + 'line') if e.get('stroke-dasharray')]
        self.assertEqual(len(dashed), len(self.report['scene']['measurements']))

    def test_the_label_of_a_measurement_has_its_number_and_distance(self):
        labels = helpers.svg_texts(self.svg, 'measurements')
        self.assertEqual(labels, ['1: 2.184 \u00c5'])

    def test_the_atoms_that_are_measured_are_named(self):
        self.assertEqual(sorted(helpers.svg_texts(self.svg, 'atom-names')), ['FE', 'N1'])

    def test_the_table_has_five_lines_for_a_measurement(self):
        lines = helpers.svg_texts(self.svg, 'table')
        self.assertEqual(len(lines), 5)
        self.assertEqual(lines[0], '1  C:601:HEM:FE - D:602:LIG:N1   2.184 \u00c5')
        self.assertEqual(lines[1], 'within 0.003 \u00c5 of the distance between the unrounded coordinates')
        self.assertEqual(lines[2], 'experimental: X-RAY DIFFRACTION; resolution 2.50 \u00c5')
        self.assertEqual(lines[3], 'B-factors 31.00 and 40.00 \u00c5\u00b2; occupancy 1.00 and 1.00')
        self.assertTrue(lines[4].startswith('scene '))

    def test_the_caption_says_what_was_drawn_and_what_was_left_out(self):
        text = ' '.join(helpers.svg_texts(self.svg, 'caption'))
        self.assertIn('Drawn: %d of 52 atoms of the model (C:601:HEM, D:602:LIG, A:2:ALA)' % len(self.report['scene']['atoms']), text)
        self.assertIn('Left out by rule: 0 hydrogen atoms, 0 atoms of other alternate locations. Skipped: 0.', text)
        self.assertIn('Method, resolution, B-factors and occupancies are read from the file as written and not checked.', text)

    def test_the_title_and_the_description(self):
        self.assertEqual(self.root.find(NS + 'title').text, 'distance figure')
        self.assertEqual(self.root.find(NS + 'desc').text, 'C:601:HEM:FE to D:602:LIG:N1 2.184 \u00c5')

    def test_a_title_is_set_in_the_figure(self):
        report, svg = figure(title='Iron and nitrogen (A)')
        root = ET.fromstring(svg)
        self.assertEqual(root.find(NS + 'title').text, 'Iron and nitrogen (A)')
        self.assertIn('Iron and nitrogen (A)', [t.text for t in root.iter(NS + 'text')])

    def test_every_number_is_written_with_two_decimals_and_is_finite(self):
        import re
        body = self.svg.decode().split('</metadata>')[1]
        for token in re.findall(r'(?<![-\w])(?:x|y|cx|cy|x1|x2|y1|y2|r)="([^"]*)"', body):
            self.assertRegex(token, r'^-?[0-9]+(\.[0-9]{2})?$')
            self.assertNotIn('nan', token)
        self.assertNotIn('-0.00', body)

    def test_the_figure_fits_in_its_canvas(self):
        for e in self.root.iter(NS + 'circle'):
            self.assertGreaterEqual(float(e.get('cx')) - float(e.get('r')), 0.0)
            self.assertLessEqual(float(e.get('cx')) + float(e.get('r')), rules.CANVAS['width'])
            self.assertGreaterEqual(float(e.get('cy')) - float(e.get('r')), 0.0)
            self.assertLessEqual(float(e.get('cy')) + float(e.get('r')), rules.CANVAS['figure_height'] + 1)

    def test_every_text_is_inside_the_canvas_height(self):
        h = float(self.root.get('height'))
        for t in self.root.iter(NS + 'text'):
            self.assertLess(float(t.get('y')), h)
            self.assertGreater(float(t.get('y')), 0)


class Drawing(unittest.TestCase):
    """The places where the drawing follows a rule of the scene: order, sides, sizes."""

    def test_text_that_looks_escaped_comes_back_as_it_was(self):
        for raw in ('&lt;', '&amp;lt;', '&quot; &amp; &gt;', '<&>"', 'a &amp; b'):
            self.assertEqual(render._unesc(render._esc(raw)), raw)

    def test_a_title_makes_the_figure_taller_by_the_height_of_the_title(self):
        a = ET.fromstring(figure()[1])
        b = ET.fromstring(figure(title='x')[1])
        self.assertEqual(int(b.get('height')) - int(a.get('height')), rules.CANVAS['title_height'])

    def test_the_background_is_as_high_as_the_figure(self):
        root = ET.fromstring(figure()[1])
        rect = next(root.iter(NS + 'rect'))
        self.assertEqual(rect.get('height'), root.get('height'))
        self.assertEqual(rect.get('width'), root.get('width'))

    def test_there_is_room_under_the_last_line(self):
        root = ET.fromstring(figure()[1])
        last = [float(t.get('y')) for g in root.iter(NS + 'g') if g.get('id') == 'caption' for t in g.iter(NS + 'text')][-1]
        room = int(root.get('height')) - last - rules.CANVAS['line_height']
        self.assertTrue(10 <= room < 11, room)

    def test_the_nearer_atom_is_painted_after_the_farther_one(self):
        from distance_figure import scene
        far = synth.Atom('HETATM', 'C1', 'C', 'TST', 'E', 701, [-6.0, 6.0, 3.0])
        near = synth.Atom('HETATM', 'O1', 'O', 'TST', 'E', 701, [-9.0, 6.0, 3.0])
        for first, second in ((far, near), (near, far)):
            report, svg = helpers.drawn(synth.cif_text(synth.heme() + [first, second]), measure=[['C:601:HEM:FE', 'C:601:HEM:NB']],
                                        axis=['C:601:HEM:NA', 'C:601:HEM:NC'], show=['E:701:TST'])
            ids = [a['id'] for a in report['scene']['atoms']]
            depth = {ident: p[2] for ident, p in zip(ids, scene.project(report['scene']))}
            self.assertNotEqual(depth['E:701:TST:C1'], depth['E:701:TST:O1'])
            circles = [e for e in ET.fromstring(svg).iter(NS + 'circle')]
            red = [i for i, e in enumerate(circles) if e.get('fill') == rules.ELEMENTS['O'][1]]
            self.assertEqual(len(red), 1)
            where = (circles[red[0]].get('cx'), circles[red[0]].get('cy'))
            grey = [i for i, e in enumerate(circles) if (e.get('cx'), e.get('cy')) == where and i != red[0]]
            self.assertEqual(len(grey), 1)
            self.assertEqual(red[0] > grey[0], depth['E:701:TST:O1'] > depth['E:701:TST:C1'])

    def test_the_label_of_a_horizontal_distance_is_above_its_line_when_nothing_is_in_the_way(self):
        c1 = synth.Atom('HETATM', 'C1', 'C', 'TST', 'E', 701, [6.0, 6.0, 3.0])
        n1 = synth.Atom('HETATM', 'N1', 'N', 'TST', 'E', 701, [6.0, 6.0, 7.0])
        report, svg = helpers.drawn(synth.cif_text(synth.heme() + [c1, n1]), measure=[['E:701:TST:C1', 'E:701:TST:N1']],
                                    axis=['C:601:HEM:NA', 'C:601:HEM:NC'])
        root = ET.fromstring(svg)
        group = next(g for g in root.iter(NS + 'g') if g.get('id') == 'measurements')
        line = next(group.iter(NS + 'line'))
        label = next(group.iter(NS + 'text'))
        self.assertAlmostEqual(float(line.get('y1')), float(line.get('y2')), 1)
        self.assertAlmostEqual(float(label.get('y')), float(line.get('y1')) - rules.CANVAS['label_offset'] + 4, 1)

    def test_an_atom_that_is_in_two_measurements_is_named_once(self):
        report, svg = figure(measure=[['C:601:HEM:FE', 'D:602:LIG:N1'], ['C:601:HEM:FE', 'C:601:HEM:NB']])
        self.assertEqual(sorted(helpers.svg_texts(svg, 'atom-names')), ['FE', 'N1', 'NB'])

    def test_the_radius_of_every_circle_follows_the_rule(self):
        report, svg = figure(show=['A:2:ALA', 'A:1:CYS'])
        scale = report['scene']['view']['scale']
        base = {row[1]: row[0] for row in rules.ELEMENTS.values()}
        seen = 0
        for e in ET.fromstring(svg).iter(NS + 'circle'):
            want = max(base[e.get('fill')] * rules.CANVAS['radius_factor'] * scale, rules.CANVAS['min_radius'])
            self.assertAlmostEqual(float(e.get('r')), want, 2)
            seen += 1
        self.assertEqual(seen, len(report['scene']['atoms']))


class Themes(unittest.TestCase):
    def test_dark_has_its_own_background_and_light_does_not_appear(self):
        report, svg = figure(theme='dark')
        text = svg.decode().split('</metadata>')[1]
        self.assertIn(rules.PALETTE['dark']['background'], text)
        self.assertNotIn(rules.PALETTE['light']['background'], text)

    def test_the_layout_is_the_same_in_both_themes(self):
        light, a = figure()
        dark, b = figure(theme='dark')
        import re
        geometry = lambda svg: re.findall(r'(?<![-\w])(?:cx|cy|x1|y1|x2|y2|r|x|y)="[^"]*"', svg.decode().split('</metadata>')[1])
        self.assertEqual(geometry(a), geometry(b))

    def test_the_colours_come_from_the_element_table(self):
        report, svg = figure()
        root = ET.fromstring(svg)
        fills = {e.get('fill') for e in root.iter(NS + 'circle')}
        self.assertLessEqual(fills, {row[1] for row in rules.ELEMENTS.values()})
        report, svg = figure(theme='dark')
        fills = {e.get('fill') for e in ET.fromstring(svg).iter(NS + 'circle')}
        self.assertLessEqual(fills, {row[2] for row in rules.ELEMENTS.values()})


class Deterministic(unittest.TestCase):
    def test_the_same_run_gives_the_same_bytes(self):
        text = helpers.pocket_cif()
        self.assertEqual(figure(text)[1], figure(text)[1])

    def test_the_figure_is_made_from_the_scene_and_the_provenance_alone(self):
        report, svg = figure()
        self.assertEqual(render.draw(report['scene'], report['provenance']), svg)

    def test_the_scene_in_the_file_is_the_scene_of_the_report(self):
        report, svg = figure()
        prov, scene, declared = render.read_embedded(svg)
        self.assertEqual(scene, report['scene'])
        self.assertEqual(prov, report['provenance'])
        self.assertEqual(declared, report['scene_sha256'])

    def test_a_file_that_is_not_a_figure_has_nothing_embedded(self):
        self.assertIsNone(render.read_embedded(b'<svg/>'))
        self.assertIsNone(render.read_embedded(b'\xff\xfe'))

    def test_the_size_of_a_figure(self):
        report, svg = figure()
        self.assertLess(len(svg), 40 * 1024)


class Helpers(unittest.TestCase):
    def test_milli_text(self):
        self.assertEqual(render.milli_text(0), '0.000')
        self.assertEqual(render.milli_text(5), '0.005')
        self.assertEqual(render.milli_text(2184), '2.184')
        self.assertEqual(render.milli_text(12000), '12.000')
        self.assertEqual(render.milli_text(-1250), '-1.250')

    def test_numbers_have_no_negative_zero(self):
        self.assertEqual(render._n(-0.001), '0.00')
        self.assertEqual(render._n(-0.0), '0.00')
        self.assertEqual(render._n(1.005), '1.00')
        self.assertEqual(render._n(12.345), '12.35' if '%.2f' % 12.345 == '12.35' else '12.34')

    def test_escaping_is_reversible_and_ascii(self):
        raw = '<a href="x">&amp; \u00c5 \u00b2</a>'
        out = render._esc(raw)
        out.encode('ascii')
        self.assertNotIn('<', out)
        self.assertNotIn('"', out)
        self.assertEqual(render._unesc(render._esc('<a "b" & c>')), '<a "b" & c>')

    def test_wrapping(self):
        self.assertEqual(render._wrap('aaa bbb ccc', 7), ['aaa bbb', 'ccc'])
        self.assertEqual(render._wrap('aaa bbb ccc', 11), ['aaa bbb ccc'])
        self.assertEqual(render._wrap('abcdefghij kl', 5), ['abcdefghij', 'kl'])
        self.assertEqual(render._wrap('', 5), [''])
        self.assertEqual(render._wrap('a', 1), ['a'])

    def test_no_line_of_the_figure_is_longer_than_the_wrap(self):
        report, svg = figure(measure=[['C:601:HEM:FE', 'D:602:LIG:N1'], ['C:601:HEM:FE', 'D:602:LIG:O6']], title='x')
        for group in ('table', 'caption'):
            for line in helpers.svg_texts(svg, group):
                self.assertLessEqual(len(line), rules.CANVAS['wrap'], line)


class Sticks(unittest.TestCase):
    def setUp(self):
        self.report, self.svg = figure(show=['A:1:CYS'])
        self.scene = self.report['scene']
        self.ids = [a['id'] for a in self.scene['atoms']]

    def per_residue(self):
        counts = {}
        for i, j in self.scene['sticks']:
            a, b = self.ids[i].rsplit(':', 1)[0], self.ids[j].rsplit(':', 1)[0]
            self.assertEqual(a, b)
            counts[a] = counts.get(a, 0) + 1
        return counts

    def test_sticks_join_atoms_of_one_residue_only(self):
        self.per_residue()

    def test_the_ligand_has_its_six_bonds_and_the_heme_its_twenty(self):
        counts = self.per_residue()
        self.assertEqual(counts['D:602:LIG'], 6)
        self.assertEqual(counts['C:601:HEM'], 20)

    def test_the_cysteine_chain(self):
        counts = self.per_residue()
        # N-CA, CA-C, C-O, CA-CB, CB-SG and CA-SG: the last one is not a bond, the stick rule is a drawing aid
        self.assertEqual(counts['A:1:CYS'], 6)

    def test_the_sticks_follow_the_rule_of_the_radii(self):
        by = {a['id']: a for a in self.scene['atoms']}
        for i, j in self.scene['sticks']:
            a, b = self.scene['atoms'][i], self.scene['atoms'][j]
            d = sum((a['xyz'][k] - b['xyz'][k]) ** 2 for k in range(3)) ** 0.5 / 1000.0
            limit = rules.ELEMENTS[a['element']][0] + rules.ELEMENTS[b['element']][0] + rules.STICK['tolerance']
            self.assertLessEqual(d, limit + 1e-9)
            self.assertGreaterEqual(d, rules.STICK['minimum'])

    def test_every_pair_the_rule_allows_has_a_stick(self):
        atoms = self.scene['atoms']
        want = set()
        for i in range(len(atoms)):
            for j in range(i + 1, len(atoms)):
                if atoms[i]['id'].rsplit(':', 1)[0] != atoms[j]['id'].rsplit(':', 1)[0]:
                    continue
                d = sum((atoms[i]['xyz'][k] - atoms[j]['xyz'][k]) ** 2 for k in range(3)) ** 0.5 / 1000.0
                limit = rules.ELEMENTS[atoms[i]['element']][0] + rules.ELEMENTS[atoms[j]['element']][0] + rules.STICK['tolerance']
                if rules.STICK['minimum'] <= d <= limit:
                    want.add((i, j))
        self.assertEqual({tuple(p) for p in self.scene['sticks']}, want)


class Labels(unittest.TestCase):
    def test_two_labels_that_would_meet_are_moved_apart(self):
        report, svg = figure(measure=[['C:601:HEM:FE', 'D:602:LIG:N1'], ['C:601:HEM:FE', 'D:602:LIG:C2'], ['C:601:HEM:FE', 'D:602:LIG:C3']],
                             axis=['C:601:HEM:NA', 'C:601:HEM:NC'])
        ys = sorted(float(t.get('y')) for t in ET.fromstring(svg).iter(NS + 'text') if (t.text or '').startswith(('1:', '2:', '3:')))
        self.assertEqual(len(ys), 3)
        for a, b in zip(ys, ys[1:]):
            self.assertGreaterEqual(b - a, 10.0)


if __name__ == '__main__':
    unittest.main()
