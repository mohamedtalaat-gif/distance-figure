"""The command line: exit codes, the files it writes, the text it prints, standard input."""
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
import unittest.mock

import distance_figure as df
from distance_figure import cli, rules

from . import helpers

POCKET = os.path.join(helpers.FIX, 'valid', 'pocket.cif')
PAIR = ['--measure', 'C:601:HEM:FE', 'D:602:LIG:N1']
AXIS = ['--axis', 'C:601:HEM:NA', 'C:601:HEM:NC']


def slurp(path, mode='rb'):
    with open(path, mode) as f:
        return f.read()


def run(argv, stdin=None):
    out, err = io.StringIO(), io.StringIO()
    status = cli.main(argv, stdout=out, stderr=err, stdin=io.BytesIO(stdin) if stdin is not None else None)
    return status, out.getvalue(), err.getvalue()


class Exit(unittest.TestCase):
    def test_drawn_is_zero(self):
        status, out, err = run([POCKET] + PAIR + AXIS)
        self.assertEqual((status, err), (0, ''))
        self.assertIn('drawn, scene ', out)

    def test_refused_is_one(self):
        status, out, err = run([POCKET, '--measure', 'C:601:HEM:XX', 'D:602:LIG:N1'] + AXIS)
        self.assertEqual((status, err), (1, ''))
        self.assertIn('atom-not-found', out)

    def test_a_wrong_command_is_two(self):
        for argv in ([], ['--measure'], [POCKET, '--theme', 'x'], [POCKET, '--model', 'a'], [POCKET, '--bogus'], [POCKET, '--metric', 'noequals'] + PAIR):
            status, out, err = run(argv)
            self.assertEqual(status, 2, argv)
            self.assertEqual(out, '', argv)
            self.assertNotEqual(err, '', argv)

    def test_a_file_that_cannot_be_read_is_two(self):
        status, out, err = run(['/nonexistent/x.cif'] + PAIR)
        self.assertEqual(status, 2)
        self.assertIn('cannot be read', err)
        self.assertNotIn('Traceback', err)

    def test_no_measurement_is_a_refusal_not_a_wrong_command(self):
        status, out, err = run([POCKET])
        self.assertEqual(status, 1)
        self.assertIn('no-measurement', out)

    def test_version(self):
        status, out, err = run(['--version'])
        self.assertEqual((status, out), (0, 'distance-figure 1.0.0\n'))

    def test_help_is_zero_and_prints_the_options(self):
        with unittest.mock.patch('sys.stdout', new=io.StringIO()) as shown:
            status = cli.main(['--help'])
        self.assertEqual(status, 0)
        for option in ('--measure', '--show', '--plane', '--axis', '--model', '--altloc', '--source', '--confidence', '--metric', '--theme',
                       '--title', '--format', '--svg', '--sidecar', '--json', '--verify', '--version'):
            self.assertIn(option, shown.getvalue())


class Files(unittest.TestCase):
    def test_svg_and_sidecar_are_written_and_agree(self):
        with tempfile.TemporaryDirectory() as d:
            svg, side = os.path.join(d, 'a.svg'), os.path.join(d, 'a.json')
            status, out, err = run([POCKET] + PAIR + AXIS + ['--svg', svg, '--sidecar', side])
            self.assertEqual(status, 0)
            report, expected = df.make(slurp(POCKET), **helpers.options())
            self.assertEqual(slurp(svg), expected)
            self.assertEqual(slurp(side), df.canonical(report) + b'\n')

    def test_nothing_is_written_for_a_refusal_except_the_sidecar(self):
        with tempfile.TemporaryDirectory() as d:
            svg, side = os.path.join(d, 'a.svg'), os.path.join(d, 'a.json')
            status, out, err = run([POCKET, '--measure', 'C:601:HEM:XX', 'D:602:LIG:N1'] + AXIS + ['--svg', svg, '--sidecar', side])
            self.assertEqual(status, 1)
            self.assertFalse(os.path.exists(svg))
            self.assertEqual(json.loads(slurp(side, 'r'))['verdict'], 'refused')

    def test_a_folder_that_does_not_exist_is_a_wrong_command(self):
        status, out, err = run([POCKET] + PAIR + AXIS + ['--svg', '/nonexistent/folder/a.svg'])
        self.assertEqual(status, 2)
        self.assertIn('cannot be written', err)

    def test_json_prints_the_report(self):
        status, out, err = run([POCKET] + PAIR + AXIS + ['--json'])
        report = json.loads(out)
        self.assertEqual(report['verdict'], 'drawn')
        self.assertEqual(report['measurements'][0]['distance'], 2.184)
        out.encode('ascii')

    def test_verify_of_a_figure_the_command_line_made(self):
        with tempfile.TemporaryDirectory() as d:
            svg = os.path.join(d, 'a.svg')
            run([POCKET] + PAIR + AXIS + ['--svg', svg])
            status, out, err = run([POCKET, '--verify', svg])
            self.assertEqual((status, err), (0, ''))
            self.assertIn('verified', out)

    def test_verify_of_a_changed_figure(self):
        with tempfile.TemporaryDirectory() as d:
            svg = os.path.join(d, 'a.svg')
            run([POCKET] + PAIR + AXIS + ['--svg', svg])
            data = slurp(svg).replace(b'2.184', b'2.185', 1)
            with open(svg, 'wb') as f:
                f.write(data)
            status, out, err = run([POCKET, '--verify', svg])
            self.assertEqual(status, 1)
            self.assertIn('differs', out)

    def test_verify_of_a_missing_figure(self):
        status, out, err = run([POCKET, '--verify', '/nonexistent/a.svg'])
        self.assertEqual(status, 2)


class Text(unittest.TestCase):
    def test_the_text_has_the_distance_the_b_factors_the_resolution_and_the_counts(self):
        status, out, err = run([POCKET] + PAIR + AXIS)
        self.assertIn('C:601:HEM:FE - D:602:LIG:N1  2.184 A', out)
        self.assertIn('within 0.003 A', out)
        self.assertIn('B 31.0 and 40.0', out)
        self.assertIn('resolution 2.50', out)
        self.assertIn('drawn 23 of 52 atoms', out)
        self.assertIn('skipped 0', out)
        self.assertIn('not checked: resolution', out)
        out.encode('ascii')

    def test_a_refusal_names_its_code_and_its_details(self):
        status, out, err = run([POCKET, '--measure', 'C:601:HEM:XX', 'D:602:LIG:N1'] + AXIS)
        self.assertIn('refused, atom-not-found:', out)
        self.assertIn('residue: C:601:HEM', out)

    def test_the_run_is_the_same_twice(self):
        self.assertEqual(run([POCKET] + PAIR + AXIS), run([POCKET] + PAIR + AXIS))


class Options(unittest.TestCase):
    def test_the_theme_reaches_the_figure(self):
        with tempfile.TemporaryDirectory() as d:
            svg = os.path.join(d, 'a.svg')
            self.assertEqual(run([POCKET] + PAIR + AXIS + ['--theme', 'dark', '--svg', svg])[0], 0)
            self.assertIn(rules.PALETTE['dark']['background'], slurp(svg).decode())
            self.assertEqual(slurp(svg), df.make(slurp(POCKET), **helpers.options(theme='dark'))[1])

    def test_a_file_over_the_cap_is_refused_and_not_cut(self):
        from structure_check.rules import DEFAULT_LIMITS
        data = slurp(POCKET)
        old = DEFAULT_LIMITS['max_bytes']
        DEFAULT_LIMITS['max_bytes'] = len(data) + 1000
        try:
            padded = data + b'\n' * 2000
            with tempfile.TemporaryDirectory() as d:
                path = os.path.join(d, 'big.cif')
                with open(path, 'wb') as f:
                    f.write(padded)
                self.assertEqual(run([path] + PAIR + AXIS)[0], 1)
                status, out, err = run([path] + PAIR + AXIS)
                self.assertIn('file-too-large', out)
                status, out, err = run(['-'] + PAIR + AXIS, stdin=padded)
                self.assertEqual(status, 1)
                self.assertIn('file-too-large', out)
                self.assertEqual(run([POCKET] + PAIR + AXIS)[0], 0)
        finally:
            DEFAULT_LIMITS['max_bytes'] = old


class Standard(unittest.TestCase):
    def test_a_dash_reads_standard_input(self):
        status, out, err = run(['-'] + PAIR + AXIS, stdin=slurp(POCKET))
        self.assertEqual(status, 0)
        self.assertIn('drawn, scene ', out)

    def test_empty_input_is_refused(self):
        status, out, err = run(['-'] + PAIR, stdin=b'')
        self.assertEqual(status, 1)
        self.assertIn('structure-refused', out)

    def test_an_input_over_the_cap_is_refused_without_reading_it_all(self):
        from structure_check.rules import DEFAULT_LIMITS
        status, out, err = run(['-'] + PAIR, stdin=b'x' * (DEFAULT_LIMITS['max_bytes'] + 10))
        self.assertEqual(status, 1)
        self.assertIn('structure-refused', out)

    def test_the_format_can_be_named(self):
        pdb = os.path.join(helpers.FIX, 'valid', 'pocket.pdb')
        status, out, err = run([pdb, '--format', 'pdb'] + PAIR + AXIS)
        self.assertEqual(status, 0)
        status, out, err = run([pdb, '--format', 'mmcif'] + PAIR + AXIS)
        self.assertEqual(status, 1)


class Process(unittest.TestCase):
    def call(self, args, stdin=None):
        env = dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p))
        return subprocess.run([sys.executable, '-m', 'distance_figure'] + args, env=env, capture_output=True, input=stdin)

    def test_the_module_runs_and_exits_with_the_same_codes(self):
        self.assertEqual(self.call([POCKET] + PAIR + AXIS).returncode, 0)
        self.assertEqual(self.call([POCKET, '--measure', 'a', 'b']).returncode, 1)
        self.assertEqual(self.call(['--bogus']).returncode, 2)
        self.assertEqual(self.call(['--version']).stdout, b'distance-figure 1.0.0\n')

    def test_standard_input_through_a_pipe(self):
        done = self.call(['-'] + PAIR + AXIS, stdin=slurp(POCKET))
        self.assertEqual(done.returncode, 0)
        self.assertIn(b'drawn, scene ', done.stdout)

    def test_no_traceback_for_a_binary_file(self):
        done = self.call(['-'] + PAIR, stdin=bytes(range(256)) * 40)
        self.assertEqual(done.returncode, 1)
        self.assertEqual(done.stderr, b'')


if __name__ == '__main__':
    unittest.main()
