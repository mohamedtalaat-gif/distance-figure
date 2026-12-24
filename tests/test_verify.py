"""Checking a figure against the structure it was drawn from."""
import unittest

import distance_figure as df

from . import fixture_list as fl, helpers, synth

# the options that draw each valid file
OPTIONS = {
    'pocket.cif': {}, 'pocket.pdb': {}, 'mini.cif': {}, 'alternate_location.cif': {'altloc': 'first'},
    'hydrogens.cif': {}, 'predicted.cif': {'source': 'predicted', 'confidence': 'pLDDT'}, 'electron_microscopy.cif': {},
    'theoretical.cif': {}, 'recorded_error.cif': {}, 'two_models.cif': {'model': 2}, 'nmr.pdb': {'model': 2},
    'no_experiment.pdb': {}, 'insertion_code.cif': {'measure': [['C:601:HEM:FE', 'D:602A:LIG:N1']]},
    'negative_number.cif': {'measure': [['C:601:HEM:FE', 'D:-3:LIG:N1']]}, 'coarse.cif': {},
}


class Verify(unittest.TestCase):
    def test_a_figure_is_verified_against_its_structure(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        out = df.verify(svg, data)
        self.assertEqual(out['verdict'], 'verified')
        self.assertEqual(out['scene_sha256'], report['scene_sha256'])
        self.assertEqual(out['problems'], [])

    def test_every_valid_file_draws_and_its_figure_is_verified(self):
        for name, extra in OPTIONS.items():
            data = helpers.fixture('valid/' + name)
            report, svg = df.make(data, **helpers.options(**extra))
            self.assertEqual(report['verdict'], 'drawn', (name, report['problems']))
            self.assertEqual(df.verify(svg, data)['verdict'], 'verified', name)

    def test_the_figure_is_verified_without_the_options_being_given(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options(theme='dark', title='A title', show=['A:2:ALA']))
        self.assertEqual(df.verify(svg, data)['verdict'], 'verified')

    def test_a_comment_added_to_the_file_changes_only_the_input_hash(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        other = data.replace(b'data_MADE_UP', b'data_MADE_UP\n# a note')
        out = df.verify(svg, other)
        self.assertEqual(out['verdict'], 'differs')
        self.assertEqual(out['problems'][0]['what'], 'provenance')
        self.assertEqual(sorted(out['problems'][0]['keys']), ['input_bytes', 'input_sha256'])

    def test_a_declared_hash_that_is_not_the_hash_of_the_scene_is_named(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        other = svg.replace(report['scene_sha256'].encode(), b'0' * 64, 1)
        self.assertNotEqual(other, svg)
        out = df.verify(other, data)
        self.assertEqual((out['verdict'], out['problems'][0]['what'], out['problems'][0]['keys']), ('differs', 'declared-hash', ['scene']))

    def test_a_moved_atom_changes_the_scene(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        other = fl.with_line(data.decode(), ('LIG', ' N1 '), lambda l: l.replace('0.600', '0.610')).encode()
        out = df.verify(svg, other)
        self.assertEqual(out['verdict'], 'differs')
        self.assertEqual(out['problems'][0]['what'], 'scene')
        self.assertIn('atoms', out['problems'][0]['keys'])
        self.assertIn('measurements', out['problems'][0]['keys'])

    def test_a_changed_b_factor_of_a_measured_atom_changes_the_scene(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        other = fl.with_line(data.decode(), ('FE', 'HEM'), lambda l: l.replace(' 31.00 ', ' 32.00 ')).encode()
        out = df.verify(svg, other)
        self.assertEqual(out['problems'][0]['what'], 'scene')
        self.assertEqual(out['problems'][0]['keys'], ['measurements'])

    def test_a_changed_resolution_changes_the_scene(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        out = df.verify(svg, data.replace(b'2.50', b'2.40'))
        self.assertEqual(out['problems'][0]['keys'], ['source'])

    def test_a_structure_the_reader_refuses_is_refused(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        out = df.verify(svg, b'hello')
        self.assertEqual(out['verdict'], 'refused')
        self.assertEqual(out['problems'][0]['code'], 'structure-refused')

    def test_a_structure_that_lacks_the_atoms_is_refused(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        out = df.verify(svg, synth.cif_text(synth.heme()).encode())
        self.assertEqual(out['verdict'], 'refused')
        self.assertIn(out['problems'][0]['code'], ('residue-not-found', 'atom-not-found'))

    def test_two_figures_of_the_same_structure_both_verify_and_differ(self):
        data = helpers.pocket_cif().encode()
        a = df.make(data, **helpers.options())[1]
        b = df.make(data, **helpers.options(theme='dark'))[1]
        self.assertNotEqual(a, b)
        self.assertEqual(df.verify(a, data)['verdict'], 'verified')
        self.assertEqual(df.verify(b, data)['verdict'], 'verified')

    def test_the_verdict_does_not_change_between_calls(self):
        data = helpers.pocket_cif().encode()
        svg = df.make(data, **helpers.options())[1]
        self.assertEqual(df.verify(svg, data), df.verify(svg, data))

    def test_a_figure_with_one_byte_changed_in_the_drawing_differs(self):
        data = helpers.pocket_cif().encode()
        svg = df.make(data, **helpers.options())[1]
        text = svg.decode()
        head, body = text.split('</metadata>')
        out = df.verify((head + '</metadata>' + body.replace('fill="#d64541"', 'fill="#d64542"', 1)).encode(), data)
        self.assertEqual(out['problems'][0]['what'], 'text')

    def test_the_provenance_of_a_verdict_names_the_input(self):
        import hashlib
        data = helpers.pocket_cif().encode()
        svg = df.make(data, **helpers.options())[1]
        out = df.verify(svg, data)
        self.assertEqual(out['provenance']['input_sha256'], hashlib.sha256(data).hexdigest())

    def test_the_types_are_checked(self):
        with self.assertRaises(TypeError):
            df.verify('text', b'x')
        with self.assertRaises(TypeError):
            df.verify(b'x', 'text')
        with self.assertRaises(TypeError):
            df.make('text', **helpers.options())


if __name__ == '__main__':
    unittest.main()
