"""The geometry behind the view: the axes of a spread by Jacobi rotations, the plane, and the rule that fixes one view."""
import math
import random
import unittest

from distance_figure import rules, view
from distance_figure.errors import Refusal

from . import synth


def matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def transpose(a):
    return [[a[j][i] for j in range(3)] for i in range(3)]


class Eigen(unittest.TestCase):
    def test_a_diagonal_matrix(self):
        values, vectors = view.eigen([[2, 0, 0], [0, 1, 0], [0, 0, 3]])
        self.assertEqual(values, [1, 2, 3])
        self.assertEqual([abs(v) for v in vectors[0]], [0, 1, 0])
        self.assertEqual([abs(v) for v in vectors[2]], [0, 0, 1])

    def test_the_zero_matrix(self):
        values, vectors = view.eigen([[0] * 3 for _ in range(3)])
        self.assertEqual(values, [0, 0, 0])
        for row in vectors:
            self.assertAlmostEqual(view.norm(row), 1.0, places=15)

    def test_the_identity_has_one_value(self):
        values, _ = view.eigen([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        self.assertEqual(values, [1, 1, 1])

    def test_a_rotated_matrix_gives_back_its_values(self):
        rng = random.Random(5)
        for trial in range(60):
            d = sorted(rng.uniform(0.05, 9.0) for _ in range(3))
            r = synth.rotation(trial)
            m = matmul(matmul(r, [[d[0], 0, 0], [0, d[1], 0], [0, 0, d[2]]]), transpose(r))
            values, vectors = view.eigen(m)
            for got, want in zip(values, d):
                self.assertAlmostEqual(got, want, places=10)
            for k in range(3):
                for i in range(3):
                    # M v = lambda v
                    mv = sum(m[i][j] * vectors[k][j] for j in range(3))
                    self.assertAlmostEqual(mv, values[k] * vectors[k][i], places=10)

    def test_the_vectors_are_orthonormal(self):
        rng = random.Random(6)
        for _ in range(40):
            a = [[rng.uniform(-3, 3) for _ in range(3)] for _ in range(3)]
            m = matmul(a, transpose(a))
            _, v = view.eigen(m)
            for i in range(3):
                for j in range(3):
                    self.assertAlmostEqual(view.dot(v[i], v[j]), 1.0 if i == j else 0.0, places=12)

    def test_the_values_come_in_ascending_order(self):
        rng = random.Random(7)
        for _ in range(40):
            a = [[rng.uniform(-3, 3) for _ in range(3)] for _ in range(3)]
            values, _ = view.eigen(matmul(a, transpose(a)))
            self.assertEqual(values, sorted(values))

    def test_two_equal_values_still_give_orthonormal_vectors(self):
        _, v = view.eigen([[2, 0, 0], [0, 2, 0], [0, 0, 5]])
        self.assertAlmostEqual(abs(v[2][2]), 1.0, places=12)

    def test_the_trace_and_the_determinant_are_kept(self):
        m = [[4.0, 1.0, 0.5], [1.0, 3.0, 0.2], [0.5, 0.2, 2.0]]
        values, _ = view.eigen(m)
        self.assertAlmostEqual(sum(values), 9.0, places=12)
        det = (m[0][0] * (m[1][1] * m[2][2] - m[1][2] ** 2) - m[0][1] * (m[0][1] * m[2][2] - m[1][2] * m[0][2])
               + m[0][2] * (m[0][1] * m[1][2] - m[1][1] * m[0][2]))
        self.assertAlmostEqual(values[0] * values[1] * values[2], det, places=10)


class Basics(unittest.TestCase):
    def test_centroid_and_spread(self):
        pts = [(0.0, 0.0, 0.0), (2.0, 0.0, 0.0), (0.0, 4.0, 0.0), (2.0, 4.0, 0.0)]
        c = view.centroid(pts)
        self.assertEqual(c, (1.0, 2.0, 0.0))
        s = view.spread(pts, c)
        self.assertEqual(s[0][0], 1.0)
        self.assertEqual(s[1][1], 4.0)
        self.assertEqual(s[0][1], 0.0)
        self.assertEqual(s[2][2], 0.0)

    def test_the_sum_does_not_depend_on_the_order(self):
        rng = random.Random(3)
        pts = [(rng.uniform(-50, 50), rng.uniform(-50, 50), rng.uniform(-50, 50)) for _ in range(200)]
        a = view.spread(pts, view.centroid(pts))
        rng.shuffle(pts)
        b = view.spread(pts, view.centroid(pts))
        self.assertEqual(a, b)

    def test_vector_products(self):
        self.assertEqual(view.cross((1, 0, 0), (0, 1, 0)), (0, 0, 1))
        self.assertEqual(view.cross((0, 1, 0), (1, 0, 0)), (0, 0, -1))
        self.assertEqual(view.dot((1, 2, 3), (4, 5, 6)), 32)
        self.assertEqual(view.norm((3, 4, 0)), 5.0)
        self.assertEqual(view.unit((0, 0, 2)), (0.0, 0.0, 1.0))
        self.assertEqual(view.minus((3, 3, 3), (1, 2, 3)), (2, 1, 0))
        self.assertEqual(view.neg((1, -2, 0)), (-1, 2, 0))


class Plane(unittest.TestCase):
    def test_the_normal_of_the_xy_plane(self):
        n = view.plane_normal([(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0)])
        self.assertAlmostEqual(abs(n[2]), 1.0, places=12)

    def test_a_tilted_plane(self):
        r = synth.rotation(11)
        pts = [tuple(sum(r[i][k] * p[k] for k in range(3)) for i in range(3)) for p in [(2, 0, 0), (0, 2, 0), (-2, 0, 0), (0, -2, 0)]]
        n = view.plane_normal(pts)
        want = tuple(r[i][2] for i in range(3))
        self.assertAlmostEqual(abs(view.dot(n, want)), 1.0, places=12)

    def test_a_line_is_not_a_plane(self):
        with self.assertRaises(Refusal) as c:
            view.plane_normal([(0, 0, 0), (1, 0, 0), (2, 0, 0)])
        self.assertEqual(c.exception.code, 'plane-bad')

    def test_a_nearly_flat_line_is_not_a_plane_either(self):
        with self.assertRaises(Refusal):
            view.plane_normal([(0, 0, 0), (1, 0.001, 0), (2, 0, 0.001)])

    def test_the_least_spread_that_still_counts(self):
        # four points on a circle of radius 0.2 A are a plane; the same on a circle of radius 0.04 A are not
        ok = [(0.2, 0, 0), (0, 0.2, 0), (-0.2, 0, 0), (0, -0.2, 0)]
        view.plane_normal(ok)
        with self.assertRaises(Refusal):
            view.plane_normal([(0.04, 0, 0), (0, 0.04, 0), (-0.04, 0, 0), (0, -0.04, 0)])


def frame_ok(test, rows):
    x, y, z = rows
    for r in rows:
        test.assertAlmostEqual(view.norm(r), 1.0, places=12)
    test.assertAlmostEqual(view.dot(x, y), 0.0, places=12)
    test.assertAlmostEqual(view.dot(x, z), 0.0, places=12)
    test.assertAlmostEqual(view.dot(y, z), 0.0, places=12)
    c = view.cross(x, y)
    for i in range(3):
        test.assertAlmostEqual(c[i], z[i], places=12)


FLAT = [(1.0, 0.0, 0.0), (-1.0, 0.1, 0.0), (0.2, 2.0, 0.0), (-0.3, -1.7, 0.0), (3.0, 0.5, 0.0), (-2.5, 0.4, 0.0)]


class FindView(unittest.TestCase):
    def test_a_flat_scene_is_seen_from_above(self):
        rows, centre, how, fallback = view.find_view(FLAT, (FLAT[0], FLAT[4]))
        frame_ok(self, rows)
        self.assertEqual(how, 'least spread')
        self.assertFalse(fallback)
        self.assertAlmostEqual(abs(rows[2][2]), 1.0, places=9)

    def test_the_first_measurement_is_horizontal(self):
        rows, _, _, _ = view.find_view(FLAT, (FLAT[0], FLAT[4]))
        d = view.minus(FLAT[4], FLAT[0])
        self.assertAlmostEqual(view.dot(d, rows[1]), 0.0, places=12)
        self.assertGreater(view.dot(d, rows[0]), 0.0)

    def test_the_farthest_atom_is_above_the_horizontal_axis(self):
        rows, centre, _, _ = view.find_view(FLAT, (FLAT[0], FLAT[4]))
        heights = [view.dot(view.minus(p, centre), rows[1]) for p in FLAT]
        top = max(heights, key=abs)
        self.assertGreater(top, 0.0)

    def test_the_plane_decides_the_viewing_axis(self):
        pts = [(1, 0, 0), (-1, 0, 0), (0, 1.1, 0), (0, -0.9, 0), (0.5, 0.3, 3.0), (0, 0.2, -2.0)]
        rows, _, how, _ = view.find_view(pts, (pts[0], pts[2]), plane_points=pts[:4])
        self.assertEqual(how, 'plane')
        self.assertAlmostEqual(abs(rows[2][2]), 1.0, places=12)
        frame_ok(self, rows)

    def test_the_axis_decides_the_viewing_axis_and_its_sign(self):
        pts = FLAT + [(0.0, 0.0, 2.0)]
        rows, _, how, _ = view.find_view(pts, (pts[0], pts[4]), axis=((0, 0, 0), (0, 0, 5)))
        self.assertEqual(how, 'axis')
        self.assertEqual(rows[2], (0.0, 0.0, 1.0))
        rows2, _, _, _ = view.find_view(pts, (pts[0], pts[4]), axis=((0, 0, 5), (0, 0, 0)))
        self.assertEqual(rows2[2], (0.0, 0.0, -1.0))
        frame_ok(self, rows2)

    def test_a_measurement_along_the_viewing_axis_falls_back_on_the_spread(self):
        pts = [(1.0, 0.0, 0.0), (-3.0, 0.2, 0.0), (0.2, 1.0, 0.0), (0.0, -0.8, 0.0), (0.0, 0.0, 1.5), (0.1, 0.0, -1.0)]
        rows, _, how, fallback = view.find_view(pts, ((0, 0, 0), (0, 0, 1.5)), axis=((0, 0, 0), (0, 0, 1)))
        self.assertTrue(fallback)
        self.assertEqual(how, 'axis')
        frame_ok(self, rows)
        self.assertGreater(abs(rows[0][0]), 0.99)

    def test_the_fallback_puts_the_farthest_atom_on_the_positive_side(self):
        pts = [(1.0, 0.0, 0.0), (-3.0, 0.2, 0.0), (0.2, 1.0, 0.0), (0.0, -0.8, 0.0), (0.0, 0.0, 1.5), (0.1, 0.0, -1.0)]
        rows, centre, _, _ = view.find_view(pts, ((0, 0, 0), (0, 0, 1.5)), axis=((0, 0, 0), (0, 0, 1)))
        far = max(pts, key=lambda p: abs(view.dot(view.minus(p, centre), rows[0])))
        self.assertGreater(view.dot(view.minus(far, centre), rows[0]), 0.0)

    def test_two_axes_of_equal_least_spread_are_refused(self):
        ring = [(math.cos(t / 3.0 * math.pi), math.sin(t / 3.0 * math.pi), 0.0) for t in range(6)]
        pts = ring + [(0.0, 0.0, 5.0), (0.0, 0.0, -5.0)]
        # a long axis and an isotropic cross-section: the two least spreads are equal
        with self.assertRaises(Refusal) as c:
            view.find_view(pts, (pts[0], pts[1]))
        self.assertEqual(c.exception.code, 'view-undetermined')

    def test_a_symmetric_scene_is_refused(self):
        pts = [(2.0, 0.0, 0.0), (-2.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, -1.0, 0.0), (0.0, 0.0, 0.1)]
        with self.assertRaises(Refusal) as c:
            view.find_view(pts, (pts[0], pts[1]))
        self.assertIn('opposite sides', c.exception.detail['reason'])

    def test_a_fixed_axis_has_no_height_to_decide_and_is_not_refused(self):
        pts = [(2.0, 0.0, 0.0), (-2.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, -1.0, 0.0)]
        rows, _, _, _ = view.find_view(pts, (pts[0], pts[1]), axis=((0, 0, 0), (0, 0, 1)))
        frame_ok(self, rows)

    def test_the_tie_width_decides(self):
        tie = rules.VIEW['tie']
        with self.assertRaises(Refusal):
            view._top_sign([1.0, -1.0 + tie * 0.9, 0.2], 'horizontal axis')
        self.assertEqual(view._top_sign([1.0, -1.0 + tie * 1.5, 0.2], 'horizontal axis'), 1.0)
        self.assertEqual(view._top_sign([-1.0, 0.5, 0.2], 'horizontal axis'), -1.0)
        self.assertEqual(view._top_sign([1.0, 1.0 - tie * 0.5, -0.3], 'horizontal axis'), 1.0)

    def test_the_axis_atoms_must_be_apart(self):
        with self.assertRaises(Refusal):
            view.find_view(FLAT, (FLAT[0], FLAT[4]), axis=((0, 0, 0), (0.4, 0, 0)))

    def test_the_rule_does_not_depend_on_the_order_of_the_points(self):
        pts = FLAT + [(0.0, 0.0, 0.4)]
        a = view.find_view(pts, (pts[0], pts[4]))
        rng = random.Random(4)
        for _ in range(10):
            shuffled = list(pts)
            rng.shuffle(shuffled)
            self.assertEqual(view.find_view(shuffled, (pts[0], pts[4])), a)

    def test_a_rigid_motion_moves_the_frame_with_the_scene(self):
        pts = FLAT + [(0.0, 0.0, 0.4)]
        rows, centre, _, _ = view.find_view(pts, (pts[0], pts[4]))
        for seed in range(30):
            r = synth.rotation(seed)
            moved = [tuple(sum(r[i][k] * p[k] for k in range(3)) + t for i, t in zip(range(3), (3.0, -2.0, 5.0))) for p in pts]
            rows2, centre2, _, _ = view.find_view(moved, (moved[0], moved[4]))
            for want, got in zip(rows, rows2):
                back = tuple(sum(r[i][k] * want[k] for k in range(3)) for i in range(3))
                for i in range(3):
                    self.assertAlmostEqual(back[i], got[i], places=9)


if __name__ == '__main__':
    unittest.main()
