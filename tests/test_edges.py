"""Selection of atoms: alternate locations, models, hydrogens, extra residues, insertion codes and negative numbers."""
import unittest

import distance_figure as df
from distance_figure import structure

from . import fixture_list as fl, helpers, synth

LIG_N1 = ['C:601:HEM:FE', 'D:602:LIG:N1']


class AlternateLocations(unittest.TestCase):
    def setUp(self):
        self.data = helpers.fixture('valid/alternate_location.cif')

    def test_refused_by_default_and_the_letters_are_named(self):
        report, svg = df.make(self.data, **helpers.options())
        p = report['problems'][0]
        self.assertEqual(p['code'], 'altloc-present')
        self.assertEqual(p['residues'], ['D:602:LIG'])
        self.assertEqual(p['letters'], ['A', 'B'])

    def test_a_residue_that_is_not_drawn_may_have_them(self):
        # the ligand carries the letters; with only the heme and the cysteine in the figure nothing is refused
        report, svg = df.make(self.data, measure=[['C:601:HEM:FE', 'C:601:HEM:NA']], axis=['C:601:HEM:NA', 'C:601:HEM:NC'], show=['A:1:CYS'])
        self.assertEqual(report['verdict'], 'drawn', report['problems'])

    def test_first_keeps_the_first_letter_and_the_atoms_without_one(self):
        report, svg = helpers.drawn(self.data, altloc='first', show=['D:602:LIG'])
        ids = [a['id'] for a in report['scene']['atoms']]
        self.assertEqual(sum(1 for i in ids if i.endswith(':C2')), 1)
        self.assertEqual(sum(1 for i in ids if i.endswith(':C3')), 1)
        self.assertEqual(report['counts']['left_out']['alternate_location'], 2)
        by = {a['id']: a for a in report['scene']['atoms']}
        self.assertEqual(by['D:602:LIG:C2']['xyz'], [1700, 0, 2900])    # the A position, not the B one, 0.4 A higher in y

    def test_the_occupancy_and_the_b_factor_of_the_kept_atom_are_printed(self):
        report, svg = helpers.drawn(self.data, altloc='first', measure=[['D:602:LIG:N1', 'D:602:LIG:C2']], show=['C:601:HEM'])
        m = report['measurements'][0]
        self.assertEqual(m['occupancy_b'], 0.6)

    def test_the_distance_to_a_kept_atom_is_the_distance_to_the_first_position(self):
        chosen = helpers.pairs_of(self.data, [['D:602:LIG:N1', 'D:602:LIG:C2']])
        self.assertEqual(chosen['measurements'][0]['distance_milli'], 1360)

    def test_the_count_is_in_the_caption(self):
        report, svg = helpers.drawn(self.data, altloc='first')
        text = ' '.join(helpers.svg_texts(svg, 'caption'))
        self.assertIn('2 atoms of other alternate locations', text)

    def test_a_file_without_letters_has_nothing_left_out(self):
        report, svg = helpers.drawn(helpers.pocket_cif(), altloc='first')
        self.assertEqual(report['counts']['left_out']['alternate_location'], 0)

    def test_the_letter_that_comes_first_is_the_alphabetical_one(self):
        atoms = fl.mini_atoms()
        out = []
        for a in atoms:
            if a.res == 'LIG' and a.name == 'C2':
                out.append(synth.Atom(a.group, a.name, a.element, a.res, a.chain, a.seq, [a.xyz[0], a.xyz[1] + 0.5, a.xyz[2]], alt='B', occ=0.5))
                out.append(synth.Atom(a.group, a.name, a.element, a.res, a.chain, a.seq, a.xyz, alt='A', occ=0.5))
            else:
                out.append(a)
        report, svg = helpers.drawn(synth.cif_text(out), altloc='first')
        by = {a['id']: a for a in report['scene']['atoms']}
        self.assertEqual(by['D:602:LIG:C2']['xyz'], [1700, 0, 2900])


class Models(unittest.TestCase):
    def test_the_first_model_by_default(self):
        data = helpers.fixture('valid/two_models.cif')
        report, svg = helpers.drawn(data)
        self.assertEqual(report['measurements'][0]['distance'], 2.184)
        self.assertEqual(report['counts']['atoms_in_model'], len(fl.mini_atoms()))

    def test_the_second_model_when_asked(self):
        data = helpers.fixture('valid/two_models.cif')
        report, svg = helpers.drawn(data, model=2)
        self.assertEqual(report['scene']['options']['model'], 2)
        # the second model is the first one moved by 0.25 A along x, so the distance is the same
        self.assertEqual(report['measurements'][0]['distance'], 2.184)
        first, _ = helpers.drawn(data)
        self.assertNotEqual(first['scene_sha256'], report['scene_sha256'])
        self.assertEqual(report['scene']['atoms'][0]['xyz'][0] - first['scene']['atoms'][0]['xyz'][0], 250)

    def test_an_nmr_file_in_pdb_format(self):
        data = helpers.fixture('valid/nmr.pdb')
        report, svg = helpers.drawn(data, model=2)
        self.assertEqual(report['source']['methods'], ['SOLUTION NMR'])
        self.assertIsNone(report['source']['resolution'])

    def test_a_model_that_is_not_there(self):
        self.assertEqual(helpers.refused(helpers.fixture('valid/two_models.cif'), model=3), 'model-not-found')


class Hydrogens(unittest.TestCase):
    def setUp(self):
        self.data = helpers.fixture('valid/hydrogens.cif')

    def test_hydrogens_are_left_out_and_counted(self):
        report, svg = helpers.drawn(self.data)
        self.assertEqual(report['counts']['left_out']['hydrogen'], 3)
        self.assertFalse([a for a in report['scene']['atoms'] if a['element'] == 'H'])

    def test_the_count_is_in_the_caption(self):
        report, svg = helpers.drawn(self.data)
        self.assertIn('3 hydrogen atoms', ' '.join(helpers.svg_texts(svg, 'caption')))

    def test_a_hydrogen_that_is_measured_is_drawn_and_the_others_are_not(self):
        report, svg = helpers.drawn(self.data, measure=[['D:602:LIG:N1', 'D:602:LIG:H1'], ['C:601:HEM:FE', 'D:602:LIG:N1']])
        drawn = [a['id'] for a in report['scene']['atoms'] if a['element'] == 'H']
        self.assertEqual(drawn, ['D:602:LIG:H1'])
        self.assertEqual(report['counts']['left_out']['hydrogen'], 2)
        self.assertEqual(report['measurements'][0]['distance'], 0.949)

    def test_a_file_without_hydrogens_has_none_left_out(self):
        report, svg = helpers.drawn(helpers.pocket_cif())
        self.assertEqual(report['counts']['left_out']['hydrogen'], 0)


class Residues(unittest.TestCase):
    def test_the_residues_of_the_measured_atoms_are_drawn_whole(self):
        report, svg = helpers.drawn(helpers.pocket_cif())
        ids = {a['id'].rsplit(':', 1)[0] for a in report['scene']['atoms']}
        self.assertEqual(ids, {'C:601:HEM', 'D:602:LIG'})
        self.assertEqual(len(report['scene']['atoms']), 17 + 6)

    def test_show_adds_a_residue_and_only_once(self):
        report, svg = helpers.drawn(helpers.pocket_cif(), show=['A:2:ALA', 'C:601:HEM', 'A:2:ALA'])
        ids = [a['id'].rsplit(':', 1)[0] for a in report['scene']['atoms']]
        self.assertEqual(sorted(set(ids)), ['A:2:ALA', 'C:601:HEM', 'D:602:LIG'])
        self.assertEqual(report['counts']['residues_shown'], ['C:601:HEM', 'D:602:LIG', 'A:2:ALA'])

    def test_the_atoms_are_in_the_order_of_their_names(self):
        report, svg = helpers.drawn(helpers.pocket_cif(), show=['A:2:ALA'])
        ids = [a['id'] for a in report['scene']['atoms']]
        self.assertEqual(ids, sorted(ids))

    def test_the_other_residues_are_counted_as_not_drawn(self):
        report, svg = helpers.drawn(helpers.pocket_cif())
        self.assertEqual(report['counts']['left_out']['other_residues'], 52 - 23)

    def test_a_plane_or_an_axis_adds_the_residue_of_its_atoms(self):
        report, svg = helpers.drawn(helpers.pocket_cif(), axis=['C:601:HEM:NA', 'A:1:CYS:SG'])
        ids = {a['id'].rsplit(':', 1)[0] for a in report['scene']['atoms']}
        self.assertIn('A:1:CYS', ids)

    def test_an_insertion_code(self):
        data = helpers.fixture('valid/insertion_code.cif')
        report, svg = helpers.drawn(data, measure=[['C:601:HEM:FE', 'D:602A:LIG:N1']])
        self.assertEqual(report['measurements'][0]['b'], 'D:602A:LIG:N1')
        self.assertEqual(helpers.refused(data), 'atom-not-found')

    def test_a_negative_residue_number(self):
        data = helpers.fixture('valid/negative_number.cif')
        report, svg = helpers.drawn(data, measure=[['C:601:HEM:FE', 'D:-3:LIG:N1']])
        self.assertEqual(report['measurements'][0]['distance'], 2.184)

    def test_a_pdb_file_names_its_residues_like_a_cif_file(self):
        report, svg = helpers.drawn(helpers.fixture('valid/pocket.pdb'))
        self.assertEqual(report['measurements'][0]['a'], 'C:601:HEM:FE')

    def test_a_missing_atom_names_the_first_atoms_the_residue_has_and_how_many(self):
        report, svg = df.make(helpers.pocket_cif().encode(), **helpers.options(measure=[['C:601:HEM:XX', 'D:602:LIG:N1']]))
        p = report['problems'][0]
        self.assertEqual(p['code'], 'atom-not-found')
        self.assertEqual(p['atom'], 'C:601:HEM:XX')
        self.assertEqual(p['atoms'], 17)
        self.assertEqual(p['names'], ['C1A', 'C2A', 'C3A', 'C4A', 'C5A', 'C6A', 'C7A', 'C8A', 'CHA', 'CHB', 'CHC', 'CHD'])


class Counts(unittest.TestCase):
    def test_nothing_is_ever_skipped(self):
        for name in ('pocket.cif', 'hydrogens.cif', 'alternate_location.cif', 'two_models.cif'):
            data = helpers.fixture('valid/' + name)
            opts = {'altloc': 'first'} if 'alternate' in name else {}
            report, svg = helpers.drawn(data, **opts)
            self.assertEqual(report['skipped'], 0)
            self.assertEqual(report['counts']['skipped'], 0)

    def test_the_counts_add_up(self):
        report, svg = helpers.drawn(helpers.fixture('valid/hydrogens.cif'))
        c = report['counts']
        left = c['left_out']
        self.assertEqual(c['atoms_drawn'] + left['hydrogen'] + left['alternate_location'] + left['other_residues'], c['atoms_in_model'])

    def test_the_counts_add_up_with_alternate_locations(self):
        report, svg = helpers.drawn(helpers.fixture('valid/alternate_location.cif'), altloc='first')
        c = report['counts']
        left = c['left_out']
        self.assertEqual(c['atoms_drawn'] + left['hydrogen'] + left['alternate_location'] + left['other_residues'], c['atoms_in_model'])


if __name__ == '__main__':
    unittest.main()
