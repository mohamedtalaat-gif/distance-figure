"""Every hostile file is refused with the code that expected.json names, by the library and by the command line."""
import io
import os
import unittest

import distance_figure as df
from distance_figure import cli, rules

from . import fixture_list, helpers

CASES = {k: v for k, v in helpers.expected().items() if v['mode'] != 'support'}


def argv(options):
    """The command line of options that the command line can say, or None."""
    out = []
    if not isinstance(options.get('measure'), list) or not options['measure']:
        return None
    # a value outside the choices of an option is a wrong command (exit 2) before it can be a refusal of the library
    if options.get('altloc', 'refuse') not in rules.ALTLOCS or options.get('source', 'file') not in rules.SOURCES \
            or options.get('theme', 'light') not in rules.THEMES:
        return None
    for pair in options['measure']:
        if len(pair) != 2:
            return None
        out += ['--measure', pair[0], pair[1]]
    for key in ('show', 'plane'):
        for v in options.get(key, []):
            out += ['--' + key, v]
    if options.get('axis'):
        if len(options['axis']) != 2:
            return None
        out += ['--axis'] + options['axis']
    for key in ('model', 'altloc', 'source', 'confidence', 'theme', 'title'):
        if options.get(key) is not None:
            out += ['--' + key, str(options[key])]
    for name, value in options.get('metrics', []):
        out += ['--metric', '%s=%s' % (name, value)]
    return out


class Files(unittest.TestCase):
    def test_how_many(self):
        self.assertGreaterEqual(len(CASES), 90)
        stored = [f for f in os.listdir(os.path.join(helpers.FIX, 'hostile'))]
        self.assertEqual(len(stored), len(helpers.expected()))

    def test_the_stored_files_are_what_the_definitions_make(self):
        for name, case in fixture_list.HOSTILE.items():
            made = case['make']()
            made = made if isinstance(made, bytes) else made.encode('utf-8')
            self.assertEqual(helpers.fixture('hostile/' + name), made, name)

    def test_the_stored_valid_files_are_what_the_definitions_make(self):
        for name, (make, _) in fixture_list.VALID.items():
            self.assertEqual(helpers.fixture('valid/' + name), make().encode('utf-8'), name)

    def test_expected_json_is_what_the_definitions_say(self):
        want = {n: {k: v for k, v in c.items() if k != 'make'} for n, c in fixture_list.HOSTILE.items()}
        self.assertEqual(helpers.expected(), want)

    def test_every_file_is_small_enough_to_keep(self):
        for name in os.listdir(os.path.join(helpers.FIX, 'hostile')):
            self.assertLess(os.path.getsize(os.path.join(helpers.FIX, 'hostile', name)), 100 * 1024, name)


class Refusals(unittest.TestCase):
    def test_every_hostile_file_is_refused_with_its_code(self):
        for name, case in sorted(CASES.items()):
            data = helpers.fixture('hostile/' + name)
            if case['mode'] == 'make':
                report, svg = df.make(data, **case['options'])
                self.assertEqual(report['verdict'], 'refused', name)
                self.assertIsNone(svg, name)
                self.assertEqual(len(report['problems']), 1, name)
                self.assertEqual(report['problems'][0]['code'], case['code'], name)
                self.assertEqual(report['problems'][0]['message'], rules.CODES[case['code']], name)
            else:
                structure = helpers.fixture(case['structure'])
                report = df.verify(data, structure)
                self.assertEqual(report['verdict'], case['verdict'], name)
                self.assertEqual(report['problems'][0]['code'], case['code'], name)

    def test_a_refusal_carries_the_input_hash_and_no_scene(self):
        import hashlib
        for name, case in sorted(CASES.items()):
            data = helpers.fixture('hostile/' + name)
            if case['mode'] != 'make':
                continue
            report, _ = df.make(data, **case['options'])
            self.assertEqual(report['provenance']['input_sha256'], hashlib.sha256(data).hexdigest(), name)
            self.assertNotIn('scene', report, name)
            self.assertNotIn('scene_sha256', report, name)

    def test_a_refusal_holds_no_path_no_date_no_machine(self):
        for name, case in sorted(CASES.items()):
            if case['mode'] != 'make':
                continue
            report, _ = df.make(helpers.fixture('hostile/' + name), **case['options'])
            text = df.canonical(report).decode()
            for word in ('/Users', '/Volumes', 'C:\\\\', 'Traceback', '202', 'localhost'):
                self.assertNotIn(word, text, (name, word))

    def test_a_valid_file_with_the_same_options_is_drawn(self):
        # the refusals above are about the file or the options, not about the base options
        report, svg = df.make(helpers.fixture('valid/mini.cif'), **fixture_list.opts())
        self.assertEqual(report['verdict'], 'drawn')

    def test_the_second_run_gives_the_same_refusal(self):
        for name, case in sorted(CASES.items()):
            if case['mode'] != 'make':
                continue
            data = helpers.fixture('hostile/' + name)
            self.assertEqual(df.make(data, **case['options']), df.make(data, **case['options']), name)


class CommandLine(unittest.TestCase):
    def test_every_file_the_command_line_can_ask_for_is_refused_with_exit_one_and_its_code(self):
        ran = 0
        for name, case in sorted(CASES.items()):
            if case['mode'] != 'make':
                continue
            args = argv(case['options'])
            if args is None:
                continue
            out, err = io.StringIO(), io.StringIO()
            status = cli.main([os.path.join(helpers.FIX, 'hostile', name)] + args, stdout=out, stderr=err)
            self.assertEqual(status, 1, (name, out.getvalue(), err.getvalue()))
            self.assertIn(case['code'], out.getvalue(), name)
            self.assertEqual(err.getvalue(), '', name)
            ran += 1
        self.assertGreaterEqual(ran, 70)

    def test_a_tampered_figure_makes_verify_exit_one(self):
        ran = 0
        for name, case in sorted(CASES.items()):
            if case['mode'] != 'verify':
                continue
            out, err = io.StringIO(), io.StringIO()
            status = cli.main([os.path.join(helpers.FIX, case['structure']), '--verify', os.path.join(helpers.FIX, 'hostile', name)], stdout=out, stderr=err)
            self.assertEqual(status, 1, name)
            self.assertIn(case['code'], out.getvalue(), name)
            ran += 1
        self.assertGreaterEqual(ran, 10)


if __name__ == '__main__':
    unittest.main()
