"""
The geometry of the figure, in plain Python floats with exact sums (math.fsum) and no library: the centre, the spread
of a set of points, the axes of that spread by the method of Jacobi, and the rule that turns a scene into one view. Only
IEEE arithmetic and square roots are used, so the same coordinates give the same numbers on every machine. MIT licence.
"""
import math

from . import rules
from .errors import Refusal


def centroid(points):
    n = float(len(points))
    return tuple(math.fsum(p[i] for p in points) / n for i in range(3))


def spread(points, centre):
    """The covariance matrix (divided by the number of points) of the points about the centre."""
    n = float(len(points))
    return [[math.fsum((p[i] - centre[i]) * (p[j] - centre[j]) for p in points) / n for j in range(3)] for i in range(3)]


def eigen(matrix):
    """
    The eigenvalues in ascending order and the unit eigenvectors of a symmetric 3 by 3 matrix, by cyclic Jacobi rotations.
    Returns (values, vectors) with vectors[i] the eigenvector of values[i].
    """
    a = [list(row) for row in matrix]
    v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    scale = a[0][0] * a[0][0] + a[1][1] * a[1][1] + a[2][2] * a[2][2]
    for _ in range(64):
        off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2]
        if off == 0.0 or off <= 1e-60 * scale:
            break
        for p, q in ((0, 1), (0, 2), (1, 2)):
            if a[p][q] == 0.0:
                continue
            theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
            t = (1.0 if theta >= 0.0 else -1.0) / (abs(theta) + math.sqrt(theta * theta + 1.0))
            c = 1.0 / math.sqrt(t * t + 1.0)
            s = t * c
            for k in range(3):
                akp, akq = a[k][p], a[k][q]
                a[k][p] = c * akp - s * akq
                a[k][q] = s * akp + c * akq
            for k in range(3):
                apk, aqk = a[p][k], a[q][k]
                a[p][k] = c * apk - s * aqk
                a[q][k] = s * apk + c * aqk
            a[p][q] = a[q][p] = 0.0
            for k in range(3):
                vkp, vkq = v[k][p], v[k][q]
                v[k][p] = c * vkp - s * vkq
                v[k][q] = s * vkp + c * vkq
    order = sorted(range(3), key=lambda i: (a[i][i], i))
    return [a[i][i] for i in order], [[v[k][i] for k in range(3)] for i in order]


def dot(u, w):
    return math.fsum((u[0] * w[0], u[1] * w[1], u[2] * w[2]))


def cross(u, w):
    return (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0])


def norm(u):
    return math.sqrt(dot(u, u))


def unit(u):
    n = norm(u)
    return (u[0] / n, u[1] / n, u[2] / n)


def minus(u, w):
    return (u[0] - w[0], u[1] - w[1], u[2] - w[2])


def neg(u):
    return (-u[0], -u[1], -u[2])


def plane_normal(points):
    """The unit normal of the least squares plane of the points, or a refusal when they do not give a plane."""
    values, vectors = eigen(spread(points, centroid(points)))
    if math.sqrt(len(points) * max(values[1], 0.0)) < rules.VIEW['plane_spread']:
        raise Refusal('plane-bad', reason='the atoms lie near a line', atoms=len(points))
    return tuple(vectors[0])


def _top_sign(heights, axis_name):
    """
    +1 when the atom that lies farthest from the axis lies on the positive side, -1 when on the negative side. Atoms
    within the tie of the farthest one count with it; when they lie on both sides the view is not fixed and is refused.
    """
    top = max(abs(h) for h in heights)
    near = {h > 0 for h in heights if abs(h) >= top - rules.VIEW['tie']}
    if len(near) == 2:
        raise Refusal('view-undetermined', reason='two atoms on opposite sides lie at one distance from the %s' % axis_name)
    return 1.0 if True in near else -1.0


def _perpendicular(points, centre, z):
    """The points about the centre with the part along z taken out."""
    out = []
    for p in points:
        r = minus(p, centre)
        along = dot(r, z)
        out.append((r[0] - along * z[0], r[1] - along * z[1], r[2] - along * z[2]))
    return out


def find_view(points, first, plane_points=None, axis=None):
    """
    The view of a scene: ((horizontal, vertical, viewing axis) as unit vectors of a right handed frame, the centre, how the
    viewing axis was chosen, whether the horizontal axis fell back to the spread). `points` are the drawn atoms in
    Angstrom, `first` the two points of the first measurement, `plane_points` the atoms of a plane or None, `axis` the two
    points of an axis from the first to the second (the viewer is on the side of the second) or None.
    """
    gap = rules.VIEW['eigen_gap']
    centre = centroid(points)
    values, vectors = eigen(spread(points, centre))
    largest = values[2]
    free = True
    if plane_points is not None:
        z = plane_normal(plane_points)
        how = 'plane'
    elif axis is not None:
        d = minus(axis[1], axis[0])
        if norm(d) < rules.VIEW['min_axis']:
            raise Refusal('view-undetermined', reason='the two atoms of the axis are closer than %s A' % rules.VIEW['min_axis'])
        z = unit(d)
        how = 'axis'
        free = False
    else:
        if values[1] - values[0] <= gap * largest:
            raise Refusal('view-undetermined', reason='the two axes of least spread are not told apart', spreads=[values[0], values[1]])
        z = tuple(vectors[0])
        how = 'least spread'
    d = minus(first[1], first[0])
    along = dot(d, z)
    v = (d[0] - along * z[0], d[1] - along * z[1], d[2] - along * z[2])
    fallback = norm(v) < rules.VIEW['min_axis']
    if fallback:
        flat = _perpendicular(points, centre, z)
        fvalues, fvectors = eigen(spread([(c[0], c[1], c[2]) for c in flat], (0.0, 0.0, 0.0)))
        if fvalues[2] - fvalues[1] <= gap * fvalues[2]:
            raise Refusal('view-undetermined', reason='the first measurement lies along the viewing axis and the spread across it is not one axis')
        x = tuple(fvectors[2])
        sign = _top_sign([dot(r, x) for r in flat], 'vertical axis')
        x = (sign * x[0], sign * x[1], sign * x[2])
    else:
        x = unit(v)
    y = cross(z, x)
    if free:
        heights = [dot(minus(p, centre), y) for p in points]
        if _top_sign(heights, 'horizontal axis') < 0:
            z = neg(z)
            y = cross(z, x)
    return (x, y, z), centre, how, fallback
