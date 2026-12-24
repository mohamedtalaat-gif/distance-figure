"""
The scene: what is drawn and what is printed beside each distance, worked out from one model of a structure and the
options. The scene is a plain dictionary of numbers and texts, and the figure is drawn from it and from nothing else, so
the hash of the scene says what the figure shows. MIT licence.
"""
import math

from . import rules, structure, view
from .errors import Refusal
from .report import rules_sha256


def milli(v):
    """A coordinate in micro-Angstrom as thousandths of Angstrom, rounded half up."""
    return (v + 500) // 1000


def distance_milli(a, b):
    """The distance of two atoms in thousandths of Angstrom, from an exact integer square root, rounded half up."""
    d2 = (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
    return (math.isqrt(d2) + 500) // 1000


def _atom_id(rid, name):
    return '%s:%s' % (rid, name)


def _facts(exp, source, confidence, metrics):
    """What is printed about the source of the coordinates, from the file or from the options, and from nothing else."""
    methods = exp['methods']
    experimental = [m for m in (methods or ()) if 'THEORETICAL' not in m]
    if source == 'predicted':
        if experimental:
            raise Refusal('source-conflict', asked='predicted', file_records=experimental)
        if confidence is None:
            raise Refusal('bad-option', option='confidence', reason='name the confidence that the B column holds, such as pLDDT')
        return {'kind': 'predicted', 'methods': methods, 'resolution': None, 'dpi': None, 'column': confidence,
                'metrics': [[n, v] for n, v in metrics]}
    if confidence is not None or metrics:
        raise Refusal('bad-option', option='confidence', reason='a confidence and metrics belong to source predicted')
    if experimental:
        kind = 'experimental'
    elif methods:
        kind = 'theoretical model'
    else:
        kind = 'not stated'
    return {'kind': kind, 'methods': methods, 'resolution': exp['resolution'], 'dpi': exp['dpi'], 'column': 'B', 'metrics': []}


def _stick_pairs(drawn):
    """The pairs of drawn atoms of one residue that the stick rule joins."""
    radius = {k: int(round(v[0] * 1000000)) for k, v in rules.ELEMENTS.items()}
    tol = int(round(rules.STICK['tolerance'] * 1000000))
    lo = int(round(rules.STICK['minimum'] * 1000000))
    pairs = []
    for i in range(len(drawn)):
        for j in range(i + 1, len(drawn)):
            a, b = drawn[i], drawn[j]
            if a['rid'] != b['rid']:
                continue
            d2 = (a['x'] - b['x']) ** 2 + (a['y'] - b['y']) ** 2 + (a['z'] - b['z']) ** 2
            limit = radius[a['element']] + radius[b['element']] + tol
            if lo * lo <= d2 <= limit * limit:
                pairs.append([i, j])
    return pairs


def select(atoms, fmt, opts, exp):
    """
    The atoms that are drawn and the measurements, for the atoms of one model and the normalized options, before any
    view is chosen. Refuses and never repairs.
    """
    by_id = structure.groups(atoms, fmt)
    named = []   # (selector text, residue id, atom name, option) in the order asked for
    for pair in opts['measure']:
        for sel in pair:
            rid, name = structure.parse_atom(sel, 'measure')
            named.append((sel, rid, name, 'measure'))
    plane_named = []
    for sel in opts['plane']:
        rid, name = structure.parse_atom(sel, 'plane')
        plane_named.append((sel, rid, name, 'plane'))
    axis_named = []
    for sel in opts['axis']:
        rid, name = structure.parse_atom(sel, 'axis')
        axis_named.append((sel, rid, name, 'axis'))
    shown = []
    for _, rid, _, _ in named + plane_named + axis_named:
        if rid not in shown:
            shown.append(rid)
    for text in opts['show']:
        rid = structure.parse_residue(text, 'show')
        if rid not in by_id:
            raise Refusal('residue-not-found', residue=rid)
        if rid not in shown:
            shown.append(rid)
    for rid in shown:
        if rid not in by_id:
            raise Refusal('atom-not-found', residue=rid, reason='the residue is not in the model')
        if len(by_id[rid]) > 1:
            raise Refusal('atom-ambiguous', residue=rid, reason='more than one residue has this name')

    alts = {}
    kept = {}
    left_alt = 0
    for rid in shown:
        members = by_id[rid][0]
        letters = sorted({a.alt for a in members if a.alt})
        if letters:
            alts[rid] = letters
        if letters and opts['altloc'] == 'first':
            kept[rid] = [a for a in members if a.alt in ('', letters[0])]
            left_alt += len(members) - len(kept[rid])
        else:
            kept[rid] = list(members)
    if alts and opts['altloc'] == 'refuse':
        raise Refusal('altloc-present', residues=sorted(alts)[:10], letters=sorted({c for v in alts.values() for c in v})[:10])

    by_name = {}
    for rid in shown:
        names = {}
        for a in kept[rid]:
            names.setdefault(structure.atom_name(a), []).append(a)
        for n, members in names.items():
            if len(members) > 1:
                raise Refusal('atom-ambiguous', atom=_atom_id(rid, n), atoms=len(members))
        by_name[rid] = {n: m[0] for n, m in names.items()}

    pinned = set()
    for sel, rid, name, option in named + plane_named + axis_named:
        if name not in by_name[rid]:
            raise Refusal('atom-not-found', atom=sel, option=option, residue=rid, atoms=len(by_name[rid]), names=sorted(by_name[rid])[:12])
        pinned.add(_atom_id(rid, name))

    drawn, left_h = [], 0
    for rid in shown:
        for name, a in by_name[rid].items():
            ident = _atom_id(rid, name)
            hydrogen = a.element in rules.HYDROGEN
            if hydrogen and ident not in pinned:
                left_h += 1
                continue
            drawn.append({'id': ident, 'rid': rid, 'atom': a, 'element': a.element, 'x': a.x, 'y': a.y, 'z': a.z})
    drawn.sort(key=lambda d: d['id'])
    for d in drawn:
        if d['element'] not in rules.ELEMENTS:
            raise Refusal('unknown-element', atom=d['id'], element=d['element'])
    if len(drawn) > rules.LIMITS['max_drawn_atoms']:
        raise Refusal('too-many-atoms', atoms=len(drawn), limit=rules.LIMITS['max_drawn_atoms'])
    index = {d['id']: i for i, d in enumerate(drawn)}

    step = structure.coordinate_step(atoms)
    bound = structure.bound_milli(step)
    facts = _facts(exp, opts['source'], opts['confidence'], opts['metrics'])
    measurements = []
    for n, (a_sel, b_sel) in enumerate(opts['measure'], start=1):
        ra, na = structure.parse_atom(a_sel, 'measure')
        rb, nb = structure.parse_atom(b_sel, 'measure')
        a, b = by_name[ra][na], by_name[rb][nb]
        measurements.append({
            'n': n, 'a': _atom_id(ra, na), 'b': _atom_id(rb, nb), 'a_element': a.element, 'b_element': b.element,
            'distance_milli': distance_milli(a, b), 'bound_milli': bound, 'b_factor_a': _r2(a.b_factor), 'b_factor_b': _r2(b.b_factor),
            'occupancy_a': _r2(a.occupancy), 'occupancy_b': _r2(b.occupancy),
        })

    return {'drawn': drawn, 'index': index, 'measurements': measurements, 'facts': facts, 'opts': opts, 'atoms': atoms,
            'shown': shown, 'by_id': by_id, 'left_h': left_h, 'left_alt': left_alt, 'step': step, 'plane': plane_named,
            'axis': axis_named}


def build(atoms, fmt, opts, exp):
    """The scene for the atoms of one model and the normalized options: what is drawn, the view and the facts."""
    chosen = select(atoms, fmt, opts, exp)
    drawn, index, measurements = chosen['drawn'], chosen['index'], chosen['measurements']
    facts, shown, by_id = chosen['facts'], chosen['shown'], chosen['by_id']
    left_h, left_alt, step = chosen['left_h'], chosen['left_alt'], chosen['step']
    plane_named, axis_named = chosen['plane'], chosen['axis']
    points = [_point(d) for d in drawn]
    first = tuple(points[index[measurements[0][k]]] for k in ('a', 'b'))
    plane_points = None
    if opts['plane']:
        plane_points = []
        for _, rid, name, _ in plane_named:
            d = drawn[index[_atom_id(rid, name)]]
            plane_points.append(_point(d))
    axis_points = None
    if opts['axis']:
        axis_points = []
        for _, rid, name, _ in axis_named:
            d = drawn[index[_atom_id(rid, name)]]
            axis_points.append(_point(d))
    rows, centre, how, fallback = view.find_view(points, first, plane_points, axis_points)
    places = rules.VIEW['matrix_decimals']
    matrix = [[_clean(round(c, places)) for c in row] for row in rows]
    centre_r = [_clean(round(c, places)) for c in centre]

    scale = _scale(drawn, matrix, centre_r)
    palette = rules.PALETTE[opts['theme']]
    scene = {
        'renderer': {'name': rules.TOOL, 'version': rules.VERSION, 'rules_sha256': rules_sha256()},
        'options': opts,
        'canvas': dict(rules.CANVAS, theme=opts['theme'], palette=palette),
        'view': {'matrix': matrix, 'centre': centre_r, 'scale': scale, 'axis': how,
                 'horizontal': 'largest spread' if fallback else 'first measurement'},
        'atoms': [{'id': d['id'], 'element': d['element'], 'xyz': [milli(d['x']), milli(d['y']), milli(d['z'])]} for d in drawn],
        'sticks': _stick_pairs(drawn),
        'measurements': measurements,
        'source': facts,
        'counts': {
            'atoms_in_model': len(atoms), 'residues_shown': list(shown), 'atoms_drawn': len(drawn),
            'left_out': {'hydrogen': left_h, 'alternate_location': left_alt,
                         'other_residues': len(atoms) - sum(len(by_id[r][0]) for r in shown)},
            'skipped': 0, 'rounding_step_micro': step,
        },
    }
    return scene


def _point(d):
    """A drawn atom in Angstrom from its coordinates rounded to thousandths, the numbers that the scene holds."""
    return (milli(d['x']) / 1000.0, milli(d['y']) / 1000.0, milli(d['z']) / 1000.0)


def _r2(v):
    """A value as it is printed, to two decimals, or None when the file does not record it."""
    return None if v is None else _clean(round(float(v), 2))


def _clean(v):
    return 0.0 if v == 0.0 else v


def _project(scene_atoms, matrix, centre):
    """The screen coordinates (horizontal, vertical, depth) in Angstrom of atoms given in thousandths of Angstrom."""
    out = []
    for a in scene_atoms:
        r = tuple(c / 1000.0 - centre[i] for i, c in enumerate(a['xyz']))
        out.append(tuple(view.dot(r, row) for row in matrix))
    return out


def _scale(drawn, matrix, centre):
    atoms = [{'xyz': [milli(d['x']), milli(d['y']), milli(d['z'])]} for d in drawn]
    pos = _project(atoms, matrix, centre)
    radius = max(rules.ELEMENTS[d['element']][0] for d in drawn) * rules.CANVAS['radius_factor']
    xs = [p[0] for p in pos]
    ys = [p[1] for p in pos]
    c = rules.CANVAS
    room_x = c['width'] - 2 * c['margin']
    room_y = c['figure_height'] - 2 * c['margin']
    s = min(c['max_scale'], room_x / (max(xs) - min(xs) + 2 * radius), room_y / (max(ys) - min(ys) + 2 * radius))
    return round(s, 6)


def project(scene):
    """The screen coordinates in Angstrom of the atoms of a scene, in the order of its atom list."""
    return _project(scene['atoms'], scene['view']['matrix'], scene['view']['centre'])
