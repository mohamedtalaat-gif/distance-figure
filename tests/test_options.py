"""The options: what is accepted, what is refused, and the limits at their edges."""
import unittest

import distance_figure as df
from distance_figure import api, rules
from distance_figure.errors import Refusal

from . import fixture_list as fl, helpers

PAIR = [['C:601:HEM:FE', 'D:602:LIG:N1']]


def code(**kw):
    try:
        api.normalize(**kw)
    except Refusal as r:
        return r.code
    return None


class Accepted(unittest.TestCase):
    def test_the_smallest_request(self):
        out = api.normalize(measure=PAIR)
        self.assertEqual(out['measure'], PAIR)
        self.assertEqual((out['altloc'], out['source'], out['theme'], out['title'], out['model']), ('refuse', 'file', 'light', None, None))

    def test_the_options_are_returned_as_plain_lists_and_strings(self):
        out = api.normalize(measure=(('C:601:HEM:FE', 'D:602:LIG:N1'),), show=('A:2:ALA',), plane=('a:1:B:C',) * 3, metrics=(('pTM', '0.8'),),
                            source='predicted', confidence='pLDDT')
        import json
        self.assertEqual(json.loads(json.dumps(out)), out)
        self.assertEqual(out['metrics'], [['pTM', '0.8']])

    def test_a_chain_may_be_empty_and_a_number_negative(self):
        api.normalize(measure=[[':601:HEM:FE', 'D:-3:LIG:N1']])

    def test_an_insertion_code_and_a_prime_in_an_atom_name(self):
        api.normalize(measure=[['C:601A:HEM:FE', "D:602:LIG:O5'"]])

    def test_a_title_of_the_allowed_characters(self):
        api.normalize(measure=PAIR, title='Fe-N 2.2 A (site 1); run: a,b/c+d_e')

    def test_the_metric_values(self):
        api.normalize(measure=PAIR, source='predicted', confidence='pLDDT', metrics=[['a', '0'], ['b', '-1.5'], ['c', '123456.123456']])

    def test_model_is_a_whole_number_from_one(self):
        api.normalize(measure=PAIR, model=1)
        api.normalize(measure=PAIR, model=999)


class Refused(unittest.TestCase):
    def test_no_measurement(self):
        self.assertEqual(code(measure=[]), 'no-measurement')
        self.assertEqual(code(), 'no-measurement')

    def test_an_option_that_is_not_a_list_is_refused_and_names_its_type(self):
        for key in ('measure', 'show', 'plane', 'axis', 'metrics'):
            for bad in (None, 1, 'x', {}, b'x'):
                kw = {'measure': PAIR}
                kw[key] = bad
                try:
                    api.normalize(**kw)
                except Refusal as r:
                    self.assertEqual(r.code, 'bad-option', (key, bad))
                    self.assertEqual(r.detail['option'], 'metrics' if key == 'metrics' else key)
                    self.assertEqual(r.detail['type'], type(bad).__name__)
                else:
                    self.fail((key, bad))

    def test_a_measurement_is_two_atoms(self):
        self.assertEqual(code(measure=[['C:601:HEM:FE']]), 'bad-option')
        self.assertEqual(code(measure=[['a', 'b', 'c']]), 'bad-option')
        self.assertEqual(code(measure=['C:601:HEM:FE']), 'bad-option')

    def test_bad_selectors_in_each_option(self):
        self.assertEqual(code(measure=[['x', 'D:602:LIG:N1']]), 'bad-selector')
        self.assertEqual(code(measure=PAIR, plane=['x', 'y', 'z']), 'bad-selector')
        self.assertEqual(code(measure=PAIR, axis=['x', 'y']), 'bad-selector')
        self.assertEqual(code(measure=PAIR, show=['x']), 'bad-selector')

    def test_a_selector_that_is_not_text_is_a_wrong_option_and_not_a_wrong_selector(self):
        self.assertEqual(code(measure=[[1, 2]]), 'bad-option')
        self.assertEqual(code(measure=PAIR, show=[None]), 'bad-option')
        self.assertEqual(code(measure=PAIR, plane=[5, 6, 7]), 'bad-option')

    def test_the_two_atoms_of_a_measurement_must_differ(self):
        self.assertEqual(code(measure=[['C:601:HEM:FE', 'C:601:HEM:FE']]), 'same-atom')

    def test_no_pair_twice_in_either_order(self):
        self.assertEqual(code(measure=PAIR + PAIR), 'duplicate-measurement')
        self.assertEqual(code(measure=PAIR + [['D:602:LIG:N1', 'C:601:HEM:FE']]), 'duplicate-measurement')

    def test_the_plane_needs_three_atoms(self):
        self.assertEqual(code(measure=PAIR, plane=['C:601:HEM:NA', 'C:601:HEM:NB']), 'plane-bad')

    def test_an_axis_is_two_atoms(self):
        self.assertEqual(code(measure=PAIR, axis=['C:601:HEM:NA']), 'bad-option')
        self.assertEqual(code(measure=PAIR, axis=['C:601:HEM:NA', 'C:601:HEM:NB', 'C:601:HEM:NC']), 'bad-option')

    def test_a_plane_and_an_axis_together(self):
        self.assertEqual(code(measure=PAIR, plane=['C:601:HEM:NA'] * 3, axis=['C:601:HEM:NA', 'C:601:HEM:NC']), 'bad-option')

    def test_model(self):
        for bad in (0, -1, '1', 1.0, True):
            self.assertEqual(code(measure=PAIR, model=bad), 'bad-option', bad)

    def test_the_choices(self):
        self.assertEqual(code(measure=PAIR, altloc='all'), 'bad-option')
        self.assertEqual(code(measure=PAIR, source='x'), 'bad-option')
        self.assertEqual(code(measure=PAIR, theme='x'), 'bad-option')

    def test_confidence_and_metrics(self):
        self.assertEqual(code(measure=PAIR, confidence='a b'), 'bad-option')
        self.assertEqual(code(measure=PAIR, confidence='x' * 21), 'bad-option')
        self.assertEqual(code(measure=PAIR, confidence=5), 'bad-option')
        for bad in (['a'], ['a', 'b', 'c'], [1, '2'], ['a', 2], ['a b', '1'], ['a', '1e5'], ['a', ''], ['a', '1.'], ['a', '.5'], ['a', '+1']):
            self.assertEqual(code(measure=PAIR, source='predicted', confidence='c', metrics=[bad]), 'bad-option', bad)

    def test_the_title(self):
        for bad in ('<', '"', "'", '&', '\\', '\u00e9', 'x\ny', 5):
            self.assertEqual(code(measure=PAIR, title=bad), 'bad-option', bad)


class Limits(unittest.TestCase):
    def pairs(self, n):
        names = ['NA', 'NB', 'NC', 'ND', 'C1A', 'C2A', 'C3A', 'C4A', 'C5A', 'C6A', 'C7A', 'C8A', 'CHA', 'CHB']
        return [['C:601:HEM:FE', 'C:601:HEM:' + names[i]] for i in range(n)]

    def test_measurements(self):
        n = rules.LIMITS['max_measures']
        self.assertIsNone(code(measure=self.pairs(n)))
        self.assertEqual(code(measure=self.pairs(n + 1)), 'too-many')

    def test_shown_residues(self):
        n = rules.LIMITS['max_show']
        self.assertIsNone(code(measure=PAIR, show=['A:2:ALA'] * n))
        self.assertEqual(code(measure=PAIR, show=['A:2:ALA'] * (n + 1)), 'too-many')

    def test_plane_atoms(self):
        n = rules.LIMITS['max_plane_atoms']
        self.assertIsNone(code(measure=PAIR, plane=['C:601:HEM:NA'] * n))
        self.assertEqual(code(measure=PAIR, plane=['C:601:HEM:NA'] * (n + 1)), 'too-many')

    def test_metrics(self):
        n = rules.LIMITS['max_metrics']
        ok = [['m%d' % i, '1'] for i in range(n)]
        self.assertIsNone(code(measure=PAIR, source='predicted', confidence='c', metrics=ok))
        self.assertEqual(code(measure=PAIR, source='predicted', confidence='c', metrics=ok + [['x', '1']]), 'too-many')

    def test_the_title(self):
        n = rules.LIMITS['max_title']
        self.assertIsNone(code(measure=PAIR, title='x' * n))
        self.assertEqual(code(measure=PAIR, title='x' * (n + 1)), 'bad-option')

    def test_twelve_measurements_are_drawn_when_the_file_has_the_atoms(self):
        text = helpers.pocket_cif()
        report, svg = df.make(text.encode(), measure=PAIR + self.pairs(11), axis=['C:601:HEM:NA', 'C:601:HEM:NC'])
        self.assertEqual(report['verdict'], 'drawn', report['problems'])
        self.assertEqual(len(report['measurements']), 12)
        self.assertEqual(len(helpers.svg_texts(svg, 'measurements')), 12)

    def test_the_number_of_drawn_atoms(self):
        old = rules.LIMITS['max_drawn_atoms']
        text = helpers.pocket_cif().encode()
        try:
            rules.LIMITS['max_drawn_atoms'] = 25      # the heme (17) and the ligand (6) are drawn: 23
            self.assertEqual(df.make(text, **helpers.options())[0]['verdict'], 'drawn')
            rules.LIMITS['max_drawn_atoms'] = 22
            report, svg = df.make(text, **helpers.options())
            self.assertEqual(report['problems'][0]['code'], 'too-many-atoms')
            self.assertEqual(report['problems'][0]['atoms'], 23)
        finally:
            rules.LIMITS['max_drawn_atoms'] = old

    def test_the_input_is_cut_by_the_reader_and_not_by_this_tool(self):
        report, svg = df.make(helpers.pocket_cif().encode(), limits={'max_bytes': 100}, **helpers.options())
        self.assertEqual(report['problems'][0]['code'], 'structure-refused')
        self.assertIn('file-too-large', report['problems'][0]['codes'])

    def test_an_unknown_reader_limit_is_refused_as_an_option(self):
        report, svg = df.make(helpers.pocket_cif().encode(), limits={'nothing': 5}, **helpers.options())
        self.assertEqual(report['problems'][0]['code'], 'bad-option')


class Types(unittest.TestCase):
    def test_make_wants_bytes(self):
        with self.assertRaises(TypeError):
            df.make(helpers.pocket_cif(), **helpers.options())

    def test_an_unknown_keyword_is_a_programming_error(self):
        with self.assertRaises(TypeError):
            df.make(b'x', measure=PAIR, colour='red')

    def test_bytearray_is_accepted(self):
        report, svg = df.make(bytearray(helpers.pocket_cif().encode()), **helpers.options())
        self.assertEqual(report['verdict'], 'drawn')


if __name__ == '__main__':
    unittest.main()
