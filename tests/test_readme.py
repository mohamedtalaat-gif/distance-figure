"""What the README states as a number, a list or an example is what the code and the files give."""
import importlib.util
import json
import os
import re
import shlex
import subprocess
import sys
import tempfile
import unittest

import distance_figure as df
from distance_figure import cli, rules, structure

from . import helpers, synth
from . import test_budget, test_distance, test_fuzz, test_reference, test_verify

HERE = helpers.HERE
ROOT = os.path.dirname(HERE)
ENTRY = {'measure': [['B:601:HEM:FE', 'C:602:A1ASU:N11']], 'axis': ['B:601:HEM:NA', 'B:601:HEM:NC']}


def readme():
    with open(os.path.join(ROOT, 'README.md'), encoding='utf-8') as f:
        return f.read()


def script(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, 'scripts', name + '.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def environment():
    return dict(os.environ, PYTHONPATH=os.pathsep.join([ROOT] + [p for p in sys.path if p]))


class Tables(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = readme()

    def test_the_table_of_codes_is_the_list_of_the_code(self):
        rows = re.findall(r'^\| `([a-z-]+)` \| (.+) \|$', self.text, re.M)
        self.assertEqual({code: sentence for code, sentence in rows if code in rules.CODES}, rules.CODES)
        self.assertIn('Nineteen codes', self.text)
        self.assertEqual(len(rules.CODES), 19)

    def test_the_table_of_options_is_the_options_of_the_command(self):
        rows = re.findall(r'^\| (`[^|]+?) \| ', self.text, re.M)
        named = {name for row in rows for name in re.findall(r'`(--[a-z-]+)', row)}
        real = {o for a in cli._parser()._actions for o in a.option_strings if o.startswith('--') and o != '--help'}
        self.assertEqual(named, real)

    def test_the_numbers_of_the_table_of_options_are_the_limits(self):
        lim = rules.LIMITS
        self.assertIn('repeatable up to %d times' % lim['max_measures'], self.text)
        self.assertIn('(3 to %d)' % lim['max_plane_atoms'], self.text)
        self.assertIn('at most %d characters' % lim['max_title'], self.text)

    def test_the_covalent_radii_are_those_of_the_rules(self):
        listed = ', '.join('%s %.2f' % (symbol.title(), row[0]) for symbol, row in rules.ELEMENTS.items())
        self.assertIn('are those of Cordero et al.: %s.' % listed, self.text)

    def test_the_limits_are_those_of_the_rules(self):
        from structure_check.rules import DEFAULT_LIMITS
        lim = rules.LIMITS
        self.assertIn('The limits are %d measurements, %d residues that are shown without a measurement, %d atoms for a plane, %d metrics, '
                      '%d characters for a title and %d drawn atoms. The reader adds its own: %d MiB for a file and %d atoms.' % (
                          lim['max_measures'], lim['max_show'], lim['max_plane_atoms'], lim['max_metrics'], lim['max_title'],
                          lim['max_drawn_atoms'], DEFAULT_LIMITS['max_bytes'] // 2 ** 20, DEFAULT_LIMITS['max_atoms']), self.text)

    def test_the_numbers_of_the_definitions(self):
        v, s = rules.VIEW, rules.STICK
        self.assertIn('shorter than %s A' % v['min_axis'], self.text)
        self.assertIn('are less than %s A apart' % v['min_axis'], self.text)
        self.assertIn('differ by %d percent or less of the largest spread' % round(v['eigen_gap'] * 100), self.text)
        self.assertIn('(within %s A)' % v['tie'], self.text)
        self.assertIn('is under %s A)' % v['plane_spread'], self.text)
        self.assertIn('at most %d pixels to the A' % rules.CANVAS['max_scale'], self.text)
        self.assertIn('plus %s A and at least %s A' % (s['tolerance'], s['minimum']), self.text)
        self.assertIn('covalent radii plus %s A)' % s['tolerance'], self.text)
        self.assertIn('Distances are in A', self.text)
        self.assertEqual(structure.bound_milli(1000), 3)
        self.assertIn('0.003 A for three decimals', self.text)
        self.assertIn('coordinates rounded to 0.001 A', self.text)

    def test_the_budgets_are_those_of_the_tests(self):
        b = test_budget
        self.assertIn('a figure within %d s for each of these sizes, all the hostile files together within %d s, a figure and a report of '
                      'the public entry of at most %d KiB each, a figure of the largest residue of less than %d MiB, a refusal report of '
                      'less than %d bytes, and a peak of memory below %d MB for the large structure and %d MB for the largest residue' % (
                          b.SECONDS_FIGURE, b.SECONDS_HOSTILE, b.FIGURE_BYTES // 1024, b.LARGE_FIGURE_BYTES // 2 ** 20, b.REFUSAL_BYTES,
                          b.MEMORY_LARGE // 10 ** 6, b.MEMORY_RESIDUE // 10 ** 6), self.text)

    def test_the_keys_of_a_report_are_those_the_readme_lists(self):
        report, svg = df.make(helpers.entry(), **ENTRY)
        for key in report:
            self.assertIn('`%s`' % key, self.text, key)
        for key in report['counts']:
            self.assertIn(key.replace('_', ' ').split()[0], self.text, key)
        for key in report['source']:
            self.assertIn(key, self.text, key)
        for key in report['view']:
            self.assertIn(key, self.text, key)
        self.assertEqual(set(report['provenance']), {'input_bytes', 'input_sha256', 'parameters_sha256', 'rules_sha256', 'structure_check',
                                                     'tool', 'tool_version'})
        self.assertEqual(set(report['measurements'][0]), {'a', 'b', 'b_factor_a', 'b_factor_b', 'distance', 'n', 'occupancy_a', 'occupancy_b',
                                                          'rounding_bound', 'scene_sha256_prefix'})

    def test_what_is_not_done_is_what_the_rules_list(self):
        self.assertEqual(len(rules.NOT_DONE), 7)
        for item in rules.NOT_DONE:
            self.assertIn('**%s**' % item['id'], self.text, item['id'])


class Measured(unittest.TestCase):
    """The numbers of the README that the tests measure again."""

    @classmethod
    def setUpClass(cls):
        cls.text = readme()

    def test_the_comparison_with_gemmi(self):
        files, count, distance, bfactor, occupancy = test_reference.largest()
        ref = helpers.reference()
        self.assertIn('%d distances between atoms in %d files' % (count, files), self.text)
        self.assertIn('compared with gemmi on %d distances' % count, self.text)
        self.assertIn('written by gemmi %s' % ref['gemmi'], self.text)
        self.assertIn('seed %d' % ref['seed'], self.text)
        self.assertIn('the largest difference being %.10f A' % distance, self.text)
        self.assertIn('the B-factors to %.1e and the occupancies to %.1e' % (bfactor, occupancy), self.text)
        self.assertLessEqual(distance, 0.0005 + 1e-6)

    def test_the_random_pairs(self):
        worst = test_distance.random_pairs()
        self.assertIn('On %d random pairs of points written to three decimals (seed 1) the largest difference between the printed distance '
                      'and the distance before rounding was %.5f A' % (test_distance.PAIRS, worst), self.text)
        self.assertIn('and %d seeded random pairs against the bound' % test_distance.PAIRS, self.text)

    def test_the_noise_of_the_view(self):
        n = rules.NOISE
        self.assertIn('over %d seeded rotations' % n['seeds'], self.text)
        self.assertIn('%s pixels when the viewing axis is the axis of least spread, %s when it is a plane, and %s when it is an axis' % (
            n['view_px']['least_spread'], n['view_px']['plane'], n['view_px']['axis']), self.text)

    def test_the_sizes_of_the_figures_and_the_reports(self):
        data = helpers.entry()
        report, svg = df.make(data, **ENTRY)
        self.assertEqual(report['counts']['atoms_in_model'], 3529)
        self.assertIn('the public entry of 3529 atoms', self.text)
        self.assertIn('its figure is %d bytes and its report %d bytes' % (len(svg), len(df.canonical(report))), self.text)
        big = synth.cif_text(synth.big()).encode('ascii')
        report, svg = df.make(big, measure=[['H:900:HEM:FE', 'L:950:LIG:N1']], axis=['H:900:HEM:NA', 'H:900:HEM:NC'])
        self.assertIn('a made-up structure of %d atoms (%d bytes)' % (report['counts']['atoms_in_model'], len(big)), self.text)
        residue = test_budget.whole_residue()
        report, svg = df.make(residue, measure=[['C:601:HEM:FE', 'C:601:HEM:NB']], axis=test_budget.HEME_AXIS, show=['D:700:BIG'])
        self.assertEqual(report['counts']['atoms_drawn'], 1000)
        self.assertIn('a residue of 983 atoms drawn whole with the heme (1000 atoms, the most that a figure holds)', self.text)
        self.assertIn('its figure is %d bytes and its report %d bytes' % (len(svg), len(df.canonical(report))), self.text)


class Examples(unittest.TestCase):
    """Every command of the README with output under it is run, and prints that."""

    @classmethod
    def setUpClass(cls):
        cls.text = readme()
        cls.pairs = re.findall(r'```bash\n(python -m distance_figure [^\n]+)\n```\n\n```\n(.*?)\n```', cls.text, re.S)

    def run_command(self, command, svg=None):
        argv = shlex.split(command)[3:]
        if svg and '--svg' in argv:
            argv[argv.index('--svg') + 1] = svg
        return subprocess.run([sys.executable, '-m', 'distance_figure'] + argv, cwd=ROOT, env=environment(), capture_output=True, text=True,
                              timeout=300)

    def test_there_are_three_examples_with_output(self):
        self.assertEqual(len(self.pairs), 3)

    def test_the_output_of_each_example_is_what_the_command_prints(self):
        with tempfile.TemporaryDirectory() as d:
            for command, shown in self.pairs:
                p = self.run_command(command, os.path.join(d, 'figure.svg'))
                self.assertEqual(p.stdout.rstrip('\n'), shown, command)

    def test_the_exit_status_the_text_says(self):
        with tempfile.TemporaryDirectory() as d:
            status = [self.run_command(command, os.path.join(d, 'figure.svg')).returncode for command, _ in self.pairs]
        self.assertEqual(status, [0, 0, 1])
        self.assertIn('the exit status is 1 when it differs', self.text)
        self.assertIn('the exit status is 1', self.text)

    def test_the_figure_of_the_readme_is_the_figure_the_command_draws(self):
        command = self.pairs[0][0]
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'figure.svg')
            self.assertEqual(self.run_command(command, path).returncode, 0)
            with open(path, 'rb') as f, open(os.path.join(ROOT, 'docs', '9BV6_iron_nitrogen.svg'), 'rb') as g:
                self.assertEqual(f.read(), g.read())
        self.assertIn('![', self.text)
        self.assertIn('](docs/9BV6_iron_nitrogen.svg)', self.text)

    def test_the_figure_of_the_readme_is_verified_against_the_entry(self):
        with open(os.path.join(ROOT, 'docs', '9BV6_iron_nitrogen.svg'), 'rb') as f:
            svg = f.read()
        self.assertEqual(df.verify(svg, helpers.entry())['verdict'], 'verified')

    def test_the_exit_codes_of_the_text(self):
        self.assertIn('The exit status is 0 when a figure is drawn or verified, 1 when the input is refused or a figure differs, and 2 when '
                      'the command is wrong.', self.text)
        self.assertEqual((cli.EXIT_OK, cli.EXIT_REFUSED, cli.EXIT_USAGE), (0, 1, 2))


class Counts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = readme()

    def test_the_count_of_tests_is_the_count_of_the_tests(self):
        m = re.search(r'\((\d+) of (\d+)\)', self.text)
        self.assertEqual(int(m.group(1)), int(m.group(2)))
        declared = script('check_test_count').declared(os.path.join(ROOT, 'tests'))
        self.assertEqual(int(m.group(1)), declared)
        with open(os.path.join(ROOT, '.github', 'workflows', 'test.yml'), encoding='utf-8') as f:
            workflow = f.read()
        self.assertIn('--min %d' % declared, workflow)
        for version in ('3.10', '3.12', '3.13'):
            self.assertIn('"%s"' % version, workflow)
        self.assertIn('Python 3.10, 3.12 and 3.13', self.text)

    def test_the_count_of_hostile_files_and_cases(self):
        expected = helpers.expected()
        modes = [c['mode'] for c in expected.values()]
        files = len(os.listdir(os.path.join(helpers.FIX, 'hostile')))
        self.assertEqual(files, len(expected))
        self.assertIn('%d files. %d are refused with their codes: %d structure files with their options' % (
            files, modes.count('make') + modes.count('verify'), modes.count('make')), self.text)
        self.assertIn('and %d figures that `--verify` refuses or finds different' % modes.count('verify'), self.text)
        self.assertEqual(modes.count('support'), 1)
        self.assertIn('All %d hostile structure files together' % modes.count('make'), self.text)
        self.assertIn('hostile structure files together are refused', self.text)

    def test_the_fuzz_run(self):
        f = test_fuzz
        self.assertIn('%d changed copies of each of %d valid files, %d random sets of options, %d random changes of the bytes of a figure' % (
            f.PER_FILE, len(test_verify.OPTIONS), f.OPTION_SETS, f.FIGURE_CHANGES), self.text)
        self.assertIn('%d random made-up structures and %d random numbers of decimals' % (f.STRUCTURES, f.DECIMAL_RUNS), self.text)
        valid = [n for n in os.listdir(os.path.join(helpers.FIX, 'valid'))]
        self.assertEqual(sorted(test_verify.OPTIONS), sorted(valid))
        self.assertIn('from a fixed seed', self.text)
        self.assertEqual(f.SEED, 20261224)

    def test_the_reference_file(self):
        ref = helpers.reference()
        self.assertEqual(len(ref['files']), 10)
        self.assertEqual(sum(len(v['pairs']) for v in ref['files'].values()), 1123)

    def test_every_test_file_and_script_is_named(self):
        for name in sorted(os.listdir(os.path.join(ROOT, 'tests'))):
            if name.startswith('test_') and name.endswith('.py'):
                self.assertIn('`%s`' % name, self.text, name)
        for name in sorted(os.listdir(os.path.join(ROOT, 'scripts'))):
            if name.endswith('.py'):
                self.assertIn(name, self.text, name)


class FaultList(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = readme()
        cls.faults = script('fault_exercise').F
        with open(os.path.join(ROOT, 'scripts', 'fault_exercise.py'), encoding='utf-8') as f:
            cls.source = f.read()

    def test_the_number_of_faults_is_the_number_in_the_readme(self):
        self.assertIn('in %d ways by hand' % len(self.faults), self.text)
        self.assertIn('All %d are caught' % len(self.faults), self.text)
        self.assertIn('I made %d changes' % len(self.faults), self.source)

    def test_the_changes_that_are_left_out_are_the_three_the_script_explains(self):
        doc = self.source.split('"""')[1]
        left = re.findall(r'^  - ', doc, re.M)
        self.assertEqual(len(left), 3)
        self.assertIn('Three more changes', self.text)

    def test_every_fault_changes_a_place_that_is_in_the_source(self):
        for i, (name, old, new, what) in enumerate(self.faults):
            with open(os.path.join(ROOT, 'distance_figure', name), encoding='utf-8') as f:
                source = f.read()
            self.assertEqual(source.count(old), 1, '%d %s' % (i, what))
            self.assertNotEqual(old, new, '%d %s' % (i, what))

    def test_no_fault_is_listed_twice(self):
        keys = [(name, old, new) for name, old, new, _ in self.faults]
        self.assertEqual(len(set(keys)), len(keys))
        self.assertEqual(len({what for _, _, _, what in self.faults}), len(self.faults))


class Words(unittest.TestCase):
    def test_the_readme_has_no_long_dashes_and_no_group_words(self):
        text = readme()
        self.assertNotIn('\u2014', text)
        self.assertNotIn('\u2013', text)
        for word in (r'\bwe\b', r'\bour\b', r'\bus\b', r'\byou\b'):
            self.assertIsNone(re.search(word, text, re.I), word)

    def test_what_the_readme_does_not_say(self):
        text = readme().lower()
        banned = ['cla' + 'ude', 'anthr' + 'opic', 'op' + 'enai', 'copi' + 'lot', 'chat' + 'gpt', 'gener' + 'ated', 'assist' + 'ant']
        for word in banned:
            self.assertNotIn(word, text, word)
        self.assertNotIn('/Us' + 'ers/', text)
        self.assertNotIn('/Vol' + 'umes/', text)
        self.assertIsNone(re.search(r'[\w.]+@[\w.]+\.\w+', text))


if __name__ == '__main__':
    unittest.main()
