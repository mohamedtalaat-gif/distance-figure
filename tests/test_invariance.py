"""What must not change when the same structure is turned, moved, written in another order or run another way."""
import os
import random
import re
import subprocess
import sys
import tempfile
import unittest

import distance_figure as df
from distance_figure import rules

from . import fixture_list as fl, helpers, synth

HEME_PLANE = ['C:601:HEM:NA', 'C:601:HEM:NB', 'C:601:HEM:NC', 'C:601:HEM:ND']
SHOW = ['C:601:HEM', 'D:602:LIG', 'A:2:ALA']
TWO = [['C:601:HEM:FE', 'D:602:LIG:N1'], ['C:601:HEM:FE', 'C:601:HEM:NA']]
MODES = {'least_spread': {}, 'plane': {'plane': HEME_PLANE}, 'axis': {'axis': ['C:601:HEM:NA', 'C:601:HEM:NC']}}


def drawing(svg):
    """The figure without its metadata and without the hash of the input, which names the file and not the scene."""
    import re
    return re.sub(r'input [0-9a-f]{12}', 'input', svg.decode().split('</metadata>')[1])


def options(extra):
    out = {'measure': TWO, 'show': SHOW}
    out.update(extra)
    return out


class Rotation(unittest.TestCase):
    """The tolerance is twice the movement measured by scripts/measure_noise.py over 300 rotations."""

    def run_mode(self, name, seeds):
        atoms = synth.pocket()
        extra = MODES[name]
        base, _ = df.make(synth.cif_text(atoms).encode(), **options(extra))
        self.assertEqual(base['verdict'], 'drawn', base['problems'])
        first = helpers.screen_px(base)
        worst = 0.0
        for seed in seeds:
            moved = synth.cif_text(synth.rotate(atoms, synth.rotation(seed), shift=(3.0, -7.0, 11.0))).encode()
            report, _ = df.make(moved, **options(extra))
            self.assertEqual(report['verdict'], 'drawn', (seed, report['problems']))
            worst = max(worst, helpers.px_difference(first, helpers.screen_px(report)))
            for a, b in zip(base['measurements'], report['measurements']):
                self.assertLessEqual(abs(a['distance'] - b['distance']), 0.0011)
        return worst

    def test_the_least_spread_view_under_rotation(self):
        worst = self.run_mode('least_spread', range(100))
        self.assertLessEqual(worst, rules.NOISE['view_px']['least_spread'])
        self.assertLessEqual(worst, 2 * rules.NOISE['view_px']['least_spread'])

    def test_the_plane_view_under_rotation(self):
        self.assertLessEqual(self.run_mode('plane', range(100)), rules.NOISE['view_px']['plane'])

    def test_the_axis_view_under_rotation(self):
        self.assertLessEqual(self.run_mode('axis', range(100)), rules.NOISE['view_px']['axis'])

    def test_the_recorded_noise_is_what_the_script_finds_for_the_first_seeds(self):
        # the recorded numbers come from 300 seeds, so a hundred of them cannot be larger
        for name in MODES:
            self.assertLessEqual(self.run_mode(name, range(100)), rules.NOISE['view_px'][name])

    def test_a_rotation_of_the_file_changes_the_hash_and_not_the_picture(self):
        atoms = synth.pocket()
        a, _ = df.make(synth.cif_text(atoms).encode(), **options(MODES['axis']))
        b, _ = df.make(synth.cif_text(synth.rotate(atoms, synth.rotation(1))).encode(), **options(MODES['axis']))
        self.assertNotEqual(a['scene_sha256'], b['scene_sha256'])
        self.assertLess(helpers.px_difference(helpers.screen_px(a), helpers.screen_px(b)), 1.0)

    def test_a_turn_about_the_viewing_axis_does_not_turn_the_picture(self):
        atoms = synth.pocket()
        a, _ = df.make(synth.cif_text(atoms).encode(), **options(MODES['axis']))
        # the axis of the view is the x axis of the file here, and the first measurement is across it
        turn = [[1, 0, 0], [0, 0, -1], [0, 1, 0]]   # a quarter turn about x
        axis = ['C:601:HEM:NA', 'C:601:HEM:NC']
        b, _ = df.make(synth.cif_text(synth.rotate(atoms, turn)).encode(), **options({'axis': axis}))
        self.assertLess(helpers.px_difference(helpers.screen_px(a), helpers.screen_px(b)), 1.0)


class Translation(unittest.TestCase):
    def test_a_move_by_whole_angstroms_leaves_the_numbers_unchanged(self):
        atoms = synth.pocket()
        identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        a, svg_a = df.make(synth.cif_text(atoms).encode(), **options(MODES['plane']))
        for shift in ((10.0, 0.0, 0.0), (-25.5, 13.0, 7.0), (100.0, -100.0, 100.0)):
            moved = synth.cif_text(synth.rotate(atoms, identity, shift=shift)).encode()
            b, svg_b = df.make(moved, **options(MODES['plane']))
            self.assertEqual([m['distance'] for m in a['measurements']], [m['distance'] for m in b['measurements']], shift)
            self.assertLess(helpers.px_difference(helpers.screen_px(a), helpers.screen_px(b)), 0.01, shift)

    def test_the_figure_body_of_a_translated_structure_is_the_same(self):
        atoms = synth.pocket()
        identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        a, svg_a = df.make(synth.cif_text(atoms).encode(), **options(MODES['axis']))
        b, svg_b = df.make(synth.cif_text(synth.rotate(atoms, identity, shift=(50.0, -20.0, 8.0))).encode(), **options(MODES['axis']))
        unhashed = lambda svg: re.sub(r'(?<![0-9a-f])[0-9a-f]{12}(?![0-9a-f])', 'H', re.sub(r'[0-9a-f]{64}', 'H', drawing(svg)))
        self.assertEqual(unhashed(svg_a), unhashed(svg_b))


class Order(unittest.TestCase):
    def test_the_order_of_the_atoms_does_not_change_the_scene_or_the_picture(self):
        atoms = synth.pocket()
        base, svg = df.make(synth.cif_text(atoms).encode(), **options(MODES['least_spread']))
        rng = random.Random(9)
        for _ in range(8):
            shuffled = list(atoms)
            rng.shuffle(shuffled)
            report, other = df.make(synth.cif_text(shuffled).encode(), **options(MODES['least_spread']))
            self.assertEqual(report['scene'], base['scene'])
            self.assertEqual(report['scene_sha256'], base['scene_sha256'])
            self.assertEqual(drawing(other), drawing(svg))

    def test_the_order_of_the_atoms_in_a_pdb_file(self):
        atoms = synth.pocket()
        base, _ = df.make(synth.pdb_text(atoms).encode(), **options(MODES['plane']))
        shuffled = list(atoms)
        random.Random(10).shuffle(shuffled)
        other, _ = df.make(synth.pdb_text(shuffled).encode(), **options(MODES['plane']))
        self.assertEqual(base['scene_sha256'], other['scene_sha256'])

    def test_the_order_of_the_residues_to_show(self):
        text = helpers.pocket_cif().encode()
        a, _ = df.make(text, measure=TWO, axis=MODES['axis']['axis'], show=['A:2:ALA', 'A:3:PHE'])
        b, _ = df.make(text, measure=TWO, axis=MODES['axis']['axis'], show=['A:3:PHE', 'A:2:ALA'])
        self.assertEqual([x['id'] for x in a['scene']['atoms']], [x['id'] for x in b['scene']['atoms']])
        self.assertEqual(a['scene']['sticks'], b['scene']['sticks'])
        self.assertEqual(a['scene']['view'], b['scene']['view'])


class OtherWays(unittest.TestCase):
    def run_cli(self, env_extra, text):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'x.cif')
            out = os.path.join(d, 'x.svg')
            with open(path, 'w') as f:
                f.write(text)
            env = dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p))
            env.update(env_extra)
            args = [sys.executable, '-m', 'distance_figure', path, '--measure', 'C:601:HEM:FE', 'D:602:LIG:N1', '--axis', 'C:601:HEM:NA',
                    'C:601:HEM:NC', '--show', 'A:2:ALA', '--svg', out]
            done = subprocess.run(args, env=env, capture_output=True, cwd=d)
            self.assertEqual(done.returncode, 0, done.stderr)
            with open(out, 'rb') as f:
                return f.read()

    def test_the_thread_count_does_not_change_a_byte(self):
        text = helpers.pocket_cif()
        names = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS')
        one = self.run_cli({n: '1' for n in names}, text)
        many = self.run_cli({n: '16' for n in names}, text)
        self.assertEqual(one, many)

    def test_the_hash_seed_of_python_does_not_change_a_byte(self):
        text = helpers.pocket_cif()
        outputs = {self.run_cli({'PYTHONHASHSEED': seed}, text) for seed in ('0', '1', '4242')}
        self.assertEqual(len(outputs), 1)

    def test_the_figure_does_not_depend_on_the_folder_it_is_made_in(self):
        text = helpers.pocket_cif()
        a = self.run_cli({}, text)
        b = self.run_cli({'LC_ALL': 'C', 'TZ': 'Pacific/Auckland'}, text)
        self.assertEqual(a, b)

    def test_the_api_and_the_command_line_give_the_same_figure(self):
        text = helpers.pocket_cif()
        report, svg = df.make(text.encode(), measure=[['C:601:HEM:FE', 'D:602:LIG:N1']], axis=['C:601:HEM:NA', 'C:601:HEM:NC'], show=['A:2:ALA'])
        self.assertEqual(self.run_cli({}, text), svg)

    def test_the_two_formats_of_one_structure_give_one_scene(self):
        a, _ = df.make(helpers.fixture('valid/pocket.cif'), **options(MODES['plane']))
        b, _ = df.make(helpers.fixture('valid/pocket.pdb'), **options(MODES['plane']))
        self.assertEqual(a['scene'], b['scene'])


if __name__ == '__main__':
    unittest.main()
