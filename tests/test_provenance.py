"""The provenance block and the shape of the report, and the pinned values of the made-up fixtures. A change that moves a
number in these files has to be made on purpose."""
import hashlib
import json
import re
import unittest

import distance_figure as df
from distance_figure import api, report as rep, rules

from . import helpers, synth

def run(**kw):
    return helpers.drawn(helpers.pocket_cif(), **kw)


class Keys(unittest.TestCase):
    def test_the_keys_of_a_drawn_report(self):
        report, svg = run()
        self.assertEqual(sorted(report), ['checked', 'counts', 'measurements', 'not_checked', 'not_done', 'problems', 'provenance', 'scene',
                                          'scene_sha256', 'skipped', 'source', 'verdict', 'view'])
        self.assertEqual(report['problems'], [])
        self.assertEqual(sorted(report['measurements'][0]), ['a', 'b', 'b_factor_a', 'b_factor_b', 'distance', 'n', 'occupancy_a', 'occupancy_b',
                                                            'rounding_bound', 'scene_sha256_prefix'])
        self.assertEqual(sorted(report['source']), ['column', 'dpi', 'kind', 'methods', 'metrics', 'resolution'])
        self.assertEqual(sorted(report['scene']['measurements'][0]), ['a', 'a_element', 'b', 'b_element', 'b_factor_a', 'b_factor_b', 'bound_milli',
                                                                      'distance_milli', 'n', 'occupancy_a', 'occupancy_b'])
        self.assertEqual(sorted(report['not_done'][0]), ['id', 'reason'])
        self.assertEqual(sorted(report['not_checked'][0]), ['item', 'status'])
        self.assertEqual(sorted(report['checked'][0]), ['how', 'item'])
        self.assertEqual(sorted(report['counts']), ['atoms_drawn', 'atoms_in_model', 'left_out', 'residues_shown', 'rounding_step_micro', 'skipped'])
        self.assertEqual(sorted(report['counts']['left_out']), ['alternate_location', 'hydrogen', 'other_residues'])

    def test_the_keys_of_a_refused_report(self):
        report, svg = df.make(b'x', **helpers.options())
        self.assertEqual(sorted(report), ['problems', 'provenance', 'verdict'])
        self.assertEqual(sorted(report['problems'][0]), ['code', 'codes', 'message', 'problems'])

    def test_the_keys_of_a_verdict(self):
        data = helpers.pocket_cif().encode()
        svg = df.make(data, **helpers.options())[1]
        out = df.verify(svg, data)
        self.assertEqual(sorted(out), ['problems', 'provenance', 'scene_sha256', 'verdict'])


class Block(unittest.TestCase):
    def test_the_keys_of_the_provenance_block(self):
        report, svg = run()
        self.assertEqual(sorted(report['provenance']), ['input_bytes', 'input_sha256', 'parameters_sha256', 'rules_sha256', 'structure_check',
                                                        'tool', 'tool_version'])
        self.assertEqual(sorted(report['provenance']['structure_check']), ['rules_sha256', 'version'])

    def test_the_values(self):
        data = helpers.pocket_cif().encode()
        report, svg = df.make(data, **helpers.options())
        p = report['provenance']
        self.assertEqual(p['input_sha256'], hashlib.sha256(data).hexdigest())
        self.assertEqual(p['input_bytes'], len(data))
        self.assertEqual(p['tool'], 'distance-figure')
        self.assertEqual(p['tool_version'], '1.0.0')
        self.assertEqual(p['rules_sha256'], rep.rules_sha256())
        self.assertEqual(p['structure_check']['rules_sha256'], api.sc.rules_sha256())
        self.assertEqual(p['structure_check']['version'], api.sc.VERSION)
        self.assertEqual(p['parameters_sha256'], hashlib.sha256(df.canonical(report['scene']['options'])).hexdigest())

    def test_the_hashes_are_hex_sha256(self):
        report, svg = run()
        p = report['provenance']
        for key in ('input_sha256', 'parameters_sha256', 'rules_sha256'):
            self.assertRegex(p[key], r'^[0-9a-f]{64}$')
        self.assertRegex(report['scene_sha256'], r'^[0-9a-f]{64}$')

    def test_no_date_no_platform_no_path_no_host(self):
        report, svg = run()
        text = json.dumps(report) + svg.decode()
        for word in ('platform', 'hostname', 'timestamp', 'date', '/Us' + 'ers', '/Vol' + 'umes', 'Darwin', 'Linux', 'python'):
            self.assertNotIn(word, text.lower() if word.islower() else text, word)
        self.assertNotRegex(text, r'20[0-9]{2}-[0-9]{2}-[0-9]{2}')

    def test_the_block_is_in_the_figure(self):
        report, svg = run()
        prov, scene, declared = df.render.read_embedded(svg)
        self.assertEqual(prov, report['provenance'])

    def test_the_hash_of_the_input_is_in_the_caption(self):
        report, svg = run()
        text = ' '.join(helpers.svg_texts(svg, 'caption'))
        self.assertIn('input %s' % report['provenance']['input_sha256'][:12], text)
        self.assertIn('rules %s' % report['provenance']['rules_sha256'][:12], text)
        self.assertIn('%s %s, rules' % (rules.TOOL, rules.VERSION), text)

    def test_a_refusal_has_the_block_without_the_parameters_when_the_options_were_not_read(self):
        report, svg = df.make(b'x', **helpers.options(model=0))
        self.assertEqual(report['problems'][0]['code'], 'bad-option')
        self.assertNotIn('parameters_sha256', report['provenance'])
        self.assertEqual(report['provenance']['input_bytes'], 1)

    def test_a_refusal_has_the_parameters_when_they_were_read(self):
        report, svg = df.make(b'x', **helpers.options())
        self.assertIn('parameters_sha256', report['provenance'])

    def test_the_parameters_do_not_change_with_the_order_of_the_keys(self):
        a = api.normalize(measure=[['C:601:HEM:FE', 'D:602:LIG:N1']], theme='dark', title='x')
        b = api.normalize(title='x', theme='dark', measure=[['C:601:HEM:FE', 'D:602:LIG:N1']])
        self.assertEqual(df.canonical(a), df.canonical(b))

    def test_other_parameters_give_another_hash_and_the_same_input_hash(self):
        data = helpers.pocket_cif().encode()
        a = df.make(data, **helpers.options())[0]['provenance']
        b = df.make(data, **helpers.options(theme='dark'))[0]['provenance']
        self.assertEqual(a['input_sha256'], b['input_sha256'])
        self.assertNotEqual(a['parameters_sha256'], b['parameters_sha256'])
        self.assertEqual(a['rules_sha256'], b['rules_sha256'])


class RulesHash(unittest.TestCase):
    def test_every_constant_that_decides_the_figure_is_in_the_hash(self):
        base = rep.rules_sha256()
        edits = [
            (rules.CANVAS, 'width', 800), (rules.LIMITS, 'max_show', 5), (rules.VIEW, 'tie', 0.02), (rules.STICK, 'tolerance', 0.5),
            (rules.DEFAULTS, 'theme', 'dark'), (rules.PALETTE['light'], 'stick', '#111111'), (rules.NOISE['view_px'], 'axis', 0.5),
            (rules.QUANTITY, 'distance', 'changed'), (rules.CODES, 'same-atom', 'changed'), (rules.ELEMENTS, 'FE', (9.9, '#000000', '#ffffff')),
        ]
        for table, key, value in edits:
            old = table[key]
            table[key] = value
            try:
                self.assertNotEqual(rep.rules_sha256(), base, key)
            finally:
                table[key] = old
        self.assertEqual(rep.rules_sha256(), base)

    def test_the_not_done_list_is_in_the_hash_and_in_every_report(self):
        base = rep.rules_sha256()
        old = list(rules.NOT_DONE)
        rules.NOT_DONE.append({'id': 'x', 'reason': 'y'})
        try:
            self.assertNotEqual(rep.rules_sha256(), base)
        finally:
            del rules.NOT_DONE[len(old):]
        report, svg = run()
        self.assertEqual(report['not_done'], rules.NOT_DONE)

    def test_the_hash_is_the_same_in_a_second_process(self):
        import subprocess
        import sys
        import os
        env = dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p), PYTHONHASHSEED='7')
        done = subprocess.run([sys.executable, '-c', 'import distance_figure.report as r; print(r.rules_sha256())'], env=env, capture_output=True, text=True)
        self.assertEqual(done.stdout.strip(), rep.rules_sha256())

    def test_the_stored_hash_of_the_rules(self):
        # a change of any constant moves this value; it is changed here on purpose and nowhere else
        with open(helpers.os.path.join(helpers.HERE, 'rules_sha256.txt')) as f:
            self.assertEqual(f.read().strip(), rep.rules_sha256())


class Pinned(unittest.TestCase):
    """The numbers of the stored made-up files. A difference means the drawing changed, which has to be intended."""

    def test_the_distances_of_the_base_figure(self):
        report, svg = run()
        m = report['measurements'][0]
        self.assertEqual((m['distance'], m['rounding_bound']), (2.184, 0.003))
        self.assertEqual((m['b_factor_a'], m['b_factor_b'], m['occupancy_a'], m['occupancy_b']), (31.0, 40.0, 1.0, 1.0))
        self.assertEqual(report['source']['resolution'], '2.50')
        self.assertEqual(report['source']['methods'], ['X-RAY DIFFRACTION'])

    def test_the_public_entry(self):
        report, svg = df.make(helpers.entry(), measure=[['B:601:HEM:FE', 'C:602:A1ASU:N11'], ['B:601:HEM:FE', 'B:601:HEM:NA']],
                              axis=['B:601:HEM:NA', 'B:601:HEM:NC'], show=['C:602:A1ASU'])
        self.assertEqual([m['distance'] for m in report['measurements']], [2.207, 2.053])
        self.assertEqual(report['measurements'][0]['b_factor_a'], 70.96)
        self.assertEqual(report['measurements'][0]['b_factor_b'], 79.66)
        self.assertEqual(report['source']['resolution'], '3.10')
        self.assertEqual(report['source']['methods'], ['X-RAY DIFFRACTION'])
        self.assertEqual(report['provenance']['input_sha256'][:12], '278bedcd852d')


if __name__ == '__main__':
    unittest.main()
