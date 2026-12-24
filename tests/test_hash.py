"""The hash of the scene: what changes it and what does not."""
import hashlib
import json
import unittest

import distance_figure as df
from distance_figure import render, report as rep_mod, rules

from . import fixture_list as fl, helpers, synth


def hash_of(text, **kw):
    report, svg = helpers.drawn(text, **kw)
    return report['scene_sha256']


def moved(atoms, name, res, dx=0.0, dy=0.0, dz=0.0):
    for a in atoms:
        if a.name == name and a.res == res:
            a.xyz = [round(a.xyz[0] + dx, 4), round(a.xyz[1] + dy, 4), round(a.xyz[2] + dz, 4)]
    return atoms


class Definition(unittest.TestCase):
    def test_the_hash_is_the_sha256_of_the_canonical_scene(self):
        report, svg = helpers.drawn(helpers.pocket_cif())
        want = hashlib.sha256(json.dumps(report['scene'], sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode('ascii')).hexdigest()
        self.assertEqual(report['scene_sha256'], want)
        self.assertEqual(render.scene_sha256(report['scene']), want)

    def test_the_same_run_gives_the_same_hash(self):
        text = helpers.pocket_cif()
        self.assertEqual(hash_of(text), hash_of(text))

    def test_the_hash_is_in_the_figure_in_full_and_beside_every_distance_in_part(self):
        text = helpers.pocket_cif()
        report, svg = helpers.drawn(text, measure=[['C:601:HEM:FE', 'D:602:LIG:N1'], ['C:601:HEM:FE', 'C:601:HEM:NA']])
        full = report['scene_sha256']
        self.assertIn('data-scene-sha256="%s"' % full, svg.decode())
        self.assertIn('Scene SHA-256 %s' % full, ' '.join(helpers.svg_texts(svg, 'caption')))
        table = helpers.svg_texts(svg, 'table')
        self.assertEqual(sum(1 for t in table if t == 'scene %s' % full[:12]), 2)
        for m in report['measurements']:
            self.assertEqual(m['scene_sha256_prefix'], full[:12])

    def test_the_scene_holds_coordinates_in_thousandths(self):
        report, svg = helpers.drawn(helpers.pocket_cif())
        by = {a['id']: a for a in report['scene']['atoms']}
        self.assertEqual(by['C:601:HEM:NA']['xyz'], [2030, 0, 0])
        self.assertEqual(by['D:602:LIG:N1']['xyz'], [600, 0, 2100])

    def test_the_scene_holds_the_view_the_palette_and_the_renderer(self):
        report, svg = helpers.drawn(helpers.pocket_cif())
        s = report['scene']
        self.assertEqual(set(s), {'atoms', 'canvas', 'counts', 'measurements', 'options', 'renderer', 'source', 'sticks', 'view'})
        self.assertEqual(s['canvas']['palette'], rules.PALETTE['light'])
        self.assertEqual(s['renderer'], {'name': rules.TOOL, 'version': rules.VERSION, 'rules_sha256': rep_mod.rules_sha256()})
        self.assertEqual(len(s['view']['matrix']), 3)


class WhatChangesIt(unittest.TestCase):
    def setUp(self):
        self.atoms = synth.pocket()
        self.base = hash_of(synth.cif_text(self.atoms, decimals=4))

    def test_a_hundredth_of_an_angstrom_in_a_drawn_atom(self):
        atoms = moved(synth.pocket(), 'C5', 'LIG', dx=0.01)
        self.assertNotEqual(hash_of(synth.cif_text(atoms, decimals=4)), self.base)

    def test_a_thousandth_of_an_angstrom_in_a_drawn_atom(self):
        atoms = moved(synth.pocket(), 'C5', 'LIG', dz=-0.001)
        self.assertNotEqual(hash_of(synth.cif_text(atoms, decimals=4)), self.base)

    def test_a_tenth_of_a_thousandth_that_does_not_cross_a_rounding_edge_does_not(self):
        # both files are written with four decimals (one atom that is not drawn has a digit there), so the stated step is the same
        first = moved(synth.pocket(), 'CA', 'GLY', dx=0.0001)
        second = moved(moved(synth.pocket(), 'CA', 'GLY', dx=0.0001), 'C5', 'LIG', dz=0.0004)   # 4.3000 -> 4.3004
        self.assertEqual(hash_of(synth.cif_text(first, decimals=4)), hash_of(synth.cif_text(second, decimals=4)))

    def test_a_digit_beyond_the_thousandth_that_changes_the_stated_step_does(self):
        atoms = moved(synth.pocket(), 'C5', 'LIG', dz=0.0004)
        self.assertNotEqual(hash_of(synth.cif_text(atoms, decimals=4)), self.base)

    def test_an_atom_that_is_not_drawn_does_not_change_it(self):
        atoms = moved(synth.pocket(), 'CA', 'GLY', dx=0.5)
        text = synth.cif_text(atoms, decimals=4)
        self.assertEqual(hash_of(text), self.base)
        self.assertNotEqual(hashlib.sha256(text.encode()).hexdigest(), hashlib.sha256(synth.cif_text(self.atoms, decimals=4).encode()).hexdigest())

    def test_the_b_factor_of_a_measured_atom(self):
        atoms = synth.pocket()
        for a in atoms:
            if a.name == 'FE':
                a.b += 0.5
        self.assertNotEqual(hash_of(synth.cif_text(atoms, decimals=4)), self.base)

    def test_the_b_factor_of_an_atom_that_is_only_drawn_is_not_in_the_scene(self):
        atoms = synth.pocket()
        for a in atoms:
            if a.name == 'C2' and a.res == 'LIG':
                a.b += 9.0
        self.assertEqual(hash_of(synth.cif_text(atoms, decimals=4)), self.base)

    def test_the_occupancy_of_a_measured_atom(self):
        atoms = synth.pocket()
        for a in atoms:
            if a.name == 'N1':
                a.occ = 0.9
        self.assertNotEqual(hash_of(synth.cif_text(atoms, decimals=4)), self.base)

    def test_the_resolution_in_the_file(self):
        self.assertNotEqual(hash_of(synth.cif_text(self.atoms, decimals=4, resolution=2.4)), self.base)

    def test_the_method_in_the_file(self):
        self.assertNotEqual(hash_of(synth.cif_text(self.atoms, decimals=4, method="'ELECTRON MICROSCOPY'")), self.base)

    def test_a_remark_of_the_file_does_not(self):
        text = synth.cif_text(self.atoms, decimals=4).replace('data_MADE_UP', 'data_OTHER_NAME')
        self.assertEqual(hash_of(text), self.base)

    def test_the_order_of_the_measurements(self):
        a = [['C:601:HEM:FE', 'D:602:LIG:N1'], ['C:601:HEM:FE', 'D:602:LIG:C5']]
        text = synth.cif_text(self.atoms, decimals=4)
        self.assertNotEqual(hash_of(text, measure=a), hash_of(text, measure=a[::-1]))

    def test_the_order_of_the_two_atoms_of_a_measurement(self):
        text = synth.cif_text(self.atoms, decimals=4)
        self.assertNotEqual(hash_of(text, measure=[['C:601:HEM:FE', 'D:602:LIG:N1']]), hash_of(text, measure=[['D:602:LIG:N1', 'C:601:HEM:FE']]))

    def test_the_theme_the_title_and_the_extra_residue(self):
        text = synth.cif_text(self.atoms, decimals=4)
        seen = {self.base, hash_of(text, theme='dark'), hash_of(text, title='A title'), hash_of(text, show=['A:2:ALA'])}
        self.assertEqual(len(seen), 4)

    def test_the_viewing_axis(self):
        text = synth.cif_text(self.atoms, decimals=4)
        plane = ['C:601:HEM:NA', 'C:601:HEM:NB', 'C:601:HEM:NC', 'C:601:HEM:ND']
        self.assertNotEqual(hash_of(text, axis=['C:601:HEM:NA', 'C:601:HEM:NC']), hash_of(text, axis=['C:601:HEM:NC', 'C:601:HEM:NA']))
        self.assertNotEqual(hash_of(text, axis=[], plane=plane, show=['A:2:ALA']), hash_of(text, axis=[], show=['A:2:ALA']))

    def test_a_changed_constant_of_the_rules(self):
        text = synth.cif_text(self.atoms, decimals=4)
        old = rules.PALETTE['light']['stick']
        rules.PALETTE['light']['stick'] = '#000000'
        try:
            changed = hash_of(text)
        finally:
            rules.PALETTE['light']['stick'] = old
        self.assertNotEqual(changed, self.base)
        self.assertEqual(hash_of(text), self.base)

    def test_the_format_of_the_file_does_not(self):
        a = hash_of(helpers.fixture('valid/pocket.cif').decode())
        b = hash_of(helpers.fixture('valid/pocket.pdb').decode())
        self.assertEqual(a, b)

    def test_the_order_of_the_atoms_in_the_file_does_not(self):
        import random
        atoms = synth.pocket()
        shuffled = list(atoms)
        random.Random(2).shuffle(shuffled)
        self.assertEqual(hash_of(synth.cif_text(atoms)), hash_of(synth.cif_text(shuffled)))


class Spread(unittest.TestCase):
    def test_hundreds_of_small_changes_give_hundreds_of_hashes(self):
        seen = set()
        for k in range(120):
            atoms = moved(synth.pocket(), 'C5', 'LIG', dx=k * 0.001)
            seen.add(hash_of(synth.cif_text(atoms, decimals=4)))
        self.assertEqual(len(seen), 120)


if __name__ == '__main__':
    unittest.main()
