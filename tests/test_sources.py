"""What the figure says about where the coordinates come from: read from the file as written, or given by the options."""
import unittest

import distance_figure as df
from distance_figure import structure

from . import fixture_list as fl, helpers


def facts(text, fmt=None):
    report, models, lines, kind = structure.read(text.encode('ascii'), fmt, None)
    return structure.experiment(lines, kind)


def source_of(text, **kw):
    report, svg = helpers.drawn(text, **kw)
    return report['source']


class Experiment(unittest.TestCase):
    def test_x_ray_resolution_and_method_of_a_cif(self):
        self.assertEqual(facts(fl.mini_cif()), {'methods': ['X-RAY DIFFRACTION'], 'resolution': '2.50', 'dpi': None})

    def test_the_same_in_a_pdb_file(self):
        self.assertEqual(facts(fl.mini_pdb()), {'methods': ['X-RAY DIFFRACTION'], 'resolution': '2.50', 'dpi': None})

    def test_electron_microscopy_resolution(self):
        self.assertEqual(facts(helpers.fixture('valid/electron_microscopy.cif').decode()),
                         {'methods': ['ELECTRON MICROSCOPY'], 'resolution': '3.20', 'dpi': None})

    def test_no_resolution_in_nmr(self):
        self.assertEqual(facts(helpers.fixture('valid/nmr.pdb').decode()), {'methods': ['SOLUTION NMR'], 'resolution': None, 'dpi': None})

    def test_nothing_recorded(self):
        self.assertEqual(facts(helpers.fixture('valid/no_experiment.pdb').decode()), {'methods': None, 'resolution': None, 'dpi': None})

    def test_a_recorded_coordinate_error(self):
        self.assertEqual(facts(helpers.fixture('valid/recorded_error.cif').decode())['dpi'], '0.31')

    def test_two_methods_in_a_pdb_file_are_both_kept(self):
        text = fl.edit(fl.mini_pdb(), 'EXPDTA    X-RAY DIFFRACTION', 'EXPDTA    X-RAY DIFFRACTION; NEUTRON DIFFRACTION')
        self.assertEqual(facts(text)['methods'], ['NEUTRON DIFFRACTION', 'X-RAY DIFFRACTION'])

    def test_two_methods_in_a_cif_loop_are_both_kept(self):
        text = fl.edit(fl.mini_cif(), "_exptl.method   'X-RAY DIFFRACTION'", "loop_\n_exptl.entry_id\n_exptl.method\nX 'X-RAY DIFFRACTION'\nX 'NEUTRON DIFFRACTION'")
        self.assertEqual(facts(text)['methods'], ['NEUTRON DIFFRACTION', 'X-RAY DIFFRACTION'])

    def test_the_smaller_of_two_resolutions_is_taken(self):
        text = fl.edit(fl.mini_cif(), '_refine.ls_d_res_high   2.50', 'loop_\n_refine.pdbx_refine_id\n_refine.ls_d_res_high\nA 2.50\nB 1.90')
        self.assertEqual(facts(text)['resolution'], '1.90')

    def test_a_question_mark_is_not_a_resolution(self):
        text = fl.edit(fl.mini_cif(), '_refine.ls_d_res_high   2.50', '_refine.ls_d_res_high   ?')
        self.assertIsNone(facts(text)['resolution'])

    def test_a_dot_is_not_a_resolution(self):
        text = fl.edit(fl.mini_cif(), '_refine.ls_d_res_high   2.50', '_refine.ls_d_res_high   .')
        self.assertIsNone(facts(text)['resolution'])

    def test_a_word_is_not_a_resolution(self):
        text = fl.edit(fl.mini_cif(), '_refine.ls_d_res_high   2.50', '_refine.ls_d_res_high   high')
        self.assertIsNone(facts(text)['resolution'])

    def test_not_applicable_in_a_pdb_file(self):
        text = fl.edit(fl.mini_pdb(), 'REMARK   2 RESOLUTION.    2.50 ANGSTROMS.', 'REMARK   2 RESOLUTION. NOT APPLICABLE.')
        self.assertIsNone(facts(text)['resolution'])

    def test_a_resolution_is_kept_as_written(self):
        text = fl.edit(fl.mini_cif(), '_refine.ls_d_res_high   2.50', '_refine.ls_d_res_high   2.5')
        self.assertEqual(facts(text)['resolution'], '2.5')

    def test_a_quoted_unknown_method_is_a_method(self):
        text = fl.edit(fl.mini_cif(), "'X-RAY DIFFRACTION'", "'SOMETHING ELSE'")
        self.assertEqual(facts(text)['methods'], ['SOMETHING ELSE'])

    def test_a_remark_that_looks_like_a_method_is_not_one(self):
        text = fl.edit(fl.mini_pdb(), 'HEADER    MADE UP FOR THE TESTS', 'HEADER    MADE UP FOR THE TESTS\nREMARK 999 EXPDTA    NEUTRON DIFFRACTION')
        self.assertEqual(facts(text)['methods'], ['X-RAY DIFFRACTION'])


class Kinds(unittest.TestCase):
    def test_an_experiment_is_experimental(self):
        s = source_of(fl.mini_cif())
        self.assertEqual((s['kind'], s['methods'], s['resolution'], s['column']), ('experimental', ['X-RAY DIFFRACTION'], '2.50', 'B'))

    def test_a_theoretical_model_is_named_as_one(self):
        s = source_of(helpers.fixture('valid/theoretical.cif').decode())
        self.assertEqual(s['kind'], 'theoretical model')
        self.assertIsNone(s['resolution'])

    def test_a_file_without_an_experiment_says_so(self):
        s = source_of(helpers.fixture('valid/no_experiment.pdb').decode())
        self.assertEqual(s['kind'], 'not stated')

    def test_a_predicted_structure_asked_for_by_the_option(self):
        s = source_of(helpers.fixture('valid/predicted.cif').decode(), source='predicted', confidence='pLDDT', metrics=[['pTM', '0.85'], ['ipTM', '0.8']])
        self.assertEqual(s['kind'], 'predicted')
        self.assertEqual(s['column'], 'pLDDT')
        self.assertEqual(s['metrics'], [['pTM', '0.85'], ['ipTM', '0.8']])
        self.assertIsNone(s['resolution'])

    def test_the_resolution_is_not_taken_for_a_prediction(self):
        text = fl.edit(helpers.fixture('valid/predicted.cif').decode(), 'data_MADE_UP', "data_MADE_UP\n_refine.ls_d_res_high 2.50")
        s = source_of(text, source='predicted', confidence='pLDDT')
        self.assertIsNone(s['resolution'])

    def test_a_prediction_in_a_file_that_says_x_ray_is_refused(self):
        self.assertEqual(helpers.refused(fl.mini_cif(), source='predicted', confidence='pLDDT'), 'source-conflict')

    def test_a_theoretical_model_may_be_a_prediction(self):
        s = source_of(helpers.fixture('valid/theoretical.cif').decode(), source='predicted', confidence='pLDDT')
        self.assertEqual(s['kind'], 'predicted')

    def test_the_options_for_a_prediction_are_refused_for_a_file(self):
        self.assertEqual(helpers.refused(fl.mini_cif(), confidence='pLDDT'), 'bad-option')
        self.assertEqual(helpers.refused(fl.mini_cif(), metrics=[['pTM', '0.8']]), 'bad-option')

    def test_the_recorded_error_is_in_the_report(self):
        s = source_of(helpers.fixture('valid/recorded_error.cif').decode())
        self.assertEqual(s['dpi'], '0.31')


class Printed(unittest.TestCase):
    def svg(self, text, **kw):
        return helpers.drawn(text, **kw)[1].decode('ascii')

    def words(self, text, group='caption', **kw):
        """The text of a group of the figure as one line, with the line breaks of the wrapping taken out."""
        return ' '.join(helpers.svg_texts(helpers.drawn(text, **kw)[1], group))

    def test_the_resolution_and_the_method_are_printed_beside_the_distance(self):
        svg = self.svg(fl.mini_cif())
        self.assertIn('experimental: X-RAY DIFFRACTION; resolution 2.50 &#197;', svg)

    def test_the_b_factors_are_printed_with_two_decimals(self):
        svg = self.svg(fl.mini_cif())
        self.assertIn('B-factors 31.00 and 40.00 &#197;&#178;', svg)

    def test_the_occupancies_are_printed(self):
        self.assertIn('occupancy 1.00 and 1.00', self.svg(fl.mini_cif()))

    def test_a_prediction_prints_the_confidence_and_not_a_resolution(self):
        svg = self.svg(helpers.fixture('valid/predicted.cif').decode(), source='predicted', confidence='pLDDT', metrics=[['pTM', '0.85']])
        self.assertIn('predicted structure; the B column holds pLDDT', svg)
        self.assertRegex(svg, r'pLDDT [0-9.]+ and [0-9.]+; occupancy')
        self.assertIn('Confidence given with the run, not checked: pTM 0.85', svg)
        self.assertNotIn('resolution', svg.split('<g id="table">')[1].split('</g>')[0])

    def test_a_recorded_error_is_printed_as_recorded_and_not_computed(self):
        text = self.words(helpers.fixture('valid/recorded_error.cif').decode())
        self.assertIn('Coordinate error recorded in the file (diffraction precision index): 0.31 \u00c5, read as written, not computed here', text)

    def test_without_a_recorded_error_the_figure_says_it_is_not_estimated(self):
        self.assertIn('Coordinate uncertainty: not recorded in the file and not estimated here', self.words(fl.mini_cif()))

    def test_a_file_without_an_experiment_prints_that(self):
        svg = self.svg(helpers.fixture('valid/no_experiment.pdb').decode())
        self.assertIn('not stated: not stated in the file; resolution not stated in the file', svg)

    def test_a_missing_b_factor_is_printed_as_not_recorded(self):
        text = fl.with_line(fl.mini_cif(), ('HETATM', ' FE '), lambda l: l.replace(' 31.00 ', ' ? '))
        self.assertIn('B-factors not recorded and', self.svg(text))

    def test_everything_taken_from_the_file_is_listed_as_not_checked(self):
        report, svg = helpers.drawn(fl.mini_cif())
        items = {n['item'] for n in report['not_checked']}
        self.assertEqual(items, {'experimental method', 'resolution', 'B-factors', 'occupancies', 'coordinate error'})
        for n in report['not_checked']:
            self.assertIn('not', n['status'])
        self.assertEqual([c['item'] for c in report['checked']], ['distances', 'atoms'])

    def test_a_prediction_lists_its_two_unchecked_items(self):
        report, svg = helpers.drawn(helpers.fixture('valid/predicted.cif').decode(), source='predicted', confidence='pLDDT')
        self.assertEqual([n['item'] for n in report['not_checked']], ['confidence metrics', 'meaning of the B column'])


if __name__ == '__main__':
    unittest.main()


class AsWritten(unittest.TestCase):
    """What the file records is read as it is written. A value that is not in the written form is not read and not guessed."""

    def test_a_method_in_small_letters_is_printed_in_capitals(self):
        text = helpers.pocket_cif().replace("'X-RAY DIFFRACTION'", "'x-ray diffraction'")
        self.assertEqual(source_of(text)['methods'], ['X-RAY DIFFRACTION'])

    def test_a_method_that_is_a_question_mark_is_not_a_method(self):
        text = helpers.pocket_cif().replace("_exptl.method   'X-RAY DIFFRACTION'", '_exptl.method   ?')
        s = source_of(text)
        self.assertEqual((s['methods'], s['kind']), (None, 'not stated'))

    def test_a_resolution_with_text_after_the_number_is_not_a_resolution(self):
        text = helpers.pocket_cif().replace('_refine.ls_d_res_high   2.50', '_refine.ls_d_res_high   2.5x')
        report, svg = helpers.drawn(text)
        self.assertIsNone(report['source']['resolution'])
        self.assertIn('resolution not stated in the file', ' '.join(helpers.svg_texts(svg, 'table')))

    def test_a_resolution_that_is_a_question_mark_is_not_stated(self):
        text = helpers.pocket_cif().replace('_refine.ls_d_res_high   2.50', '_refine.ls_d_res_high   ?')
        self.assertIsNone(source_of(text)['resolution'])

    def test_an_experiment_line_with_the_technique_in_the_wrong_column_is_not_read(self):
        text = helpers.fixture('valid/pocket.pdb').decode().replace('EXPDTA    X-RAY DIFFRACTION', 'EXPDTA   X-RAY DIFFRACTION')
        self.assertIsNone(source_of(text)['methods'])

    def test_several_methods_in_one_record_are_each_read(self):
        text = helpers.fixture('valid/pocket.pdb').decode().replace('EXPDTA    X-RAY DIFFRACTION', 'EXPDTA    X-RAY DIFFRACTION; NEUTRON DIFFRACTION')
        self.assertEqual(source_of(text)['methods'], ['NEUTRON DIFFRACTION', 'X-RAY DIFFRACTION'])

    def test_the_smallest_of_several_resolutions_and_of_several_precision_indices(self):
        lines = ['data_x', 'loop_', '_refine.ls_d_res_high', '_refine.pdbx_overall_SU_R_Blow_DPI', '2.5 0.31', '2.0 0.25', '#']
        self.assertEqual(structure.experiment(lines, 'mmcif'), {'methods': None, 'resolution': '2.0', 'dpi': '0.25'})

    def test_a_residue_without_an_author_number_is_found_by_its_label_number(self):
        text = helpers.pocket_cif().replace(' 24.00 1 CYS A ', ' 24.00 ? CYS A ')
        self.assertIn(' 24.00 ? CYS A ', text)
        report, svg = helpers.drawn(text, show=['A:1:CYS'])
        self.assertIn('A:1:CYS', report['counts']['residues_shown'])
