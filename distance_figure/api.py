"""
The entry points: draw a figure from the bytes of a structure file and the measurements, or check a figure against the
structure it was drawn from. A run either draws the whole figure or is refused with a code; nothing is repaired and
nothing is left out without a count. The report holds no date, no machine and no path. MIT licence.
"""
import hashlib
import re

import structure_check as sc
from structure_check.rules import DEFAULT_LIMITS

from . import render, rules, scene as scene_mod, structure
from .errors import Refusal
from .report import canonical, rules_sha256

_NAME = re.compile(r'[A-Za-z0-9_-]{1,20}')
_VALUE = re.compile(r'-?[0-9]{1,6}(\.[0-9]{1,6})?')
_TITLE = re.compile(r'[A-Za-z0-9 ,.:;()+/_-]*')


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _bad(option, **detail):
    return Refusal('bad-option', option=option, **detail)


def _list(option, value):
    """A list or a tuple as a list; anything else is refused with the name of its type."""
    if not isinstance(value, (list, tuple)):
        raise _bad(option, reason='a list is needed', type=type(value).__name__[:30])
    return list(value)


def _texts(option, value, count=None):
    """A list of text, and of exactly this many items when a count is given."""
    items = _list(option, value)
    if count is not None and len(items) != count:
        raise _bad(option, reason='%d items are needed' % count, items=len(items))
    for t in items:
        if not isinstance(t, str):
            raise _bad(option, reason='text is needed', type=type(t).__name__[:30])
    return items


def normalize(measure=(), show=(), plane=(), axis=(), model=None, altloc='refuse', source='file', confidence=None,
              metrics=(), theme='light', title=None):
    """The options as the plain values of a scene, or a refusal."""
    lim = rules.LIMITS
    pairs = [_texts('measure', p, 2) for p in _list('measure', measure)]
    show, plane, metrics = _texts('show', show), _texts('plane', plane), _list('metrics', metrics)
    axis = _texts('axis', axis)
    if not pairs:
        raise Refusal('no-measurement')
    if len(pairs) > lim['max_measures'] or len(show) > lim['max_show'] or len(plane) > lim['max_plane_atoms'] or len(metrics) > lim['max_metrics']:
        raise Refusal('too-many', measurements=len(pairs), shown=len(show), plane_atoms=len(plane), metrics=len(metrics))
    seen = set()
    for a, b in pairs:
        ra, na = structure.parse_atom(a, 'measure')
        rb, nb = structure.parse_atom(b, 'measure')
        if (ra, na) == (rb, nb):
            raise Refusal('same-atom', atom=a)
        key = frozenset(((ra, na), (rb, nb)))
        if key in seen:
            raise Refusal('duplicate-measurement', a=a, b=b)
        seen.add(key)
    for t in plane:
        structure.parse_atom(t, 'plane')
    for t in axis:
        structure.parse_atom(t, 'axis')
    for t in show:
        structure.parse_residue(t, 'show')
    if plane and len(plane) < 3:
        raise Refusal('plane-bad', reason='a plane needs at least three atoms', atoms=len(plane))
    if axis and len(axis) != 2:
        raise _bad('axis', reason='an axis is two atoms', items=len(axis))
    if plane and axis:
        raise _bad('axis', reason='give a plane or an axis, not both')
    if model is not None and (isinstance(model, bool) or not isinstance(model, int) or model < 1):
        raise _bad('model', value=str(model)[:20])
    if altloc not in rules.ALTLOCS:
        raise _bad('altloc', value=str(altloc)[:20], allowed=list(rules.ALTLOCS))
    if source not in rules.SOURCES:
        raise _bad('source', value=str(source)[:20], allowed=list(rules.SOURCES))
    if theme not in rules.THEMES:
        raise _bad('theme', value=str(theme)[:20], allowed=list(rules.THEMES))
    if confidence is not None and not (isinstance(confidence, str) and _NAME.fullmatch(confidence)):
        raise _bad('confidence', value=str(confidence)[:20])
    clean = []
    for m in metrics:
        name, value = _texts('metrics', m, 2)
        if not _NAME.fullmatch(name) or not _VALUE.fullmatch(value):
            raise _bad('metric', value=str(m)[:30], reason='use NAME and a number')
        clean.append([name, value])
    if title is not None and (not isinstance(title, str) or len(title) > lim['max_title'] or not _TITLE.fullmatch(title)):
        raise _bad('title', reason='at most %d characters of letters, digits, space and ,.:;()+/_-' % lim['max_title'])
    return {'measure': pairs, 'show': show, 'plane': plane, 'axis': axis,
            'model': model, 'altloc': altloc, 'source': source, 'confidence': confidence, 'metrics': clean, 'theme': theme,
            'title': title}


def _provenance(data, opts):
    return {
        'input_sha256': _sha(data), 'input_bytes': len(data), 'parameters_sha256': _sha(canonical(opts)),
        'rules_sha256': rules_sha256(), 'structure_check': {'version': sc.VERSION, 'rules_sha256': sc.rules_sha256()},
        'tool': rules.TOOL, 'tool_version': rules.VERSION,
    }


def _refused(data, refusal, opts=None):
    prov = {'input_sha256': _sha(data), 'input_bytes': len(data), 'rules_sha256': rules_sha256(),
            'structure_check': {'version': sc.VERSION, 'rules_sha256': sc.rules_sha256()}, 'tool': rules.TOOL,
            'tool_version': rules.VERSION}
    if opts is not None:
        prov['parameters_sha256'] = _sha(canonical(opts))
    problem = {'code': refusal.code, 'message': rules.CODES[refusal.code]}
    problem.update(refusal.detail)
    return {'verdict': 'refused', 'problems': [problem], 'provenance': prov}


def _drawn_report(scene, prov, digest):
    s = scene['source']
    if s['kind'] == 'predicted':
        not_checked = [{'item': 'confidence metrics', 'status': 'given with the run, not checked'},
                       {'item': 'meaning of the B column', 'status': 'the run says it holds %s; the file is read as written, not checked' % s['column']}]
    else:
        not_checked = [{'item': 'experimental method', 'status': 'read from the file as written, not checked'},
                       {'item': 'resolution', 'status': 'read from the file as written, not checked'},
                       {'item': 'B-factors', 'status': 'read from the file as written, not checked'},
                       {'item': 'occupancies', 'status': 'read from the file as written, not checked'}]
        not_checked.append({'item': 'coordinate error', 'status': ('recorded in the file as %s A, read as written, not computed here' % s['dpi'])
                            if s['dpi'] else 'not recorded in the file and not estimated here'})
    rows = []
    for m in scene['measurements']:
        rows.append({'n': m['n'], 'a': m['a'], 'b': m['b'], 'distance': m['distance_milli'] / 1000.0,
                     'rounding_bound': m['bound_milli'] / 1000.0, 'b_factor_a': m['b_factor_a'], 'b_factor_b': m['b_factor_b'],
                     'occupancy_a': m['occupancy_a'], 'occupancy_b': m['occupancy_b'], 'scene_sha256_prefix': digest[:12]})
    return {
        'verdict': 'drawn', 'scene_sha256': digest, 'measurements': rows, 'source': s, 'counts': scene['counts'],
        'view': scene['view'], 'checked': [
            {'item': 'distances', 'how': 'computed from the coordinates with exact integer arithmetic'},
            {'item': 'atoms', 'how': 'each named atom is exactly one atom of the model, with the alternate-location rule applied'}],
        'not_checked': not_checked, 'not_done': rules.NOT_DONE, 'skipped': scene['counts']['skipped'], 'problems': [],
        'scene': scene, 'provenance': prov,
    }


def make(data, fmt=None, *, limits=None, **options):
    """
    Draws the figure. Returns (report, svg bytes); the bytes are None when the run is refused. `options` are measure,
    show, plane, axis, model, altloc, source, confidence, metrics, theme and title.
    """
    if not isinstance(data, (bytes, bytearray)):
        raise TypeError('data must be bytes')
    data = bytes(data)
    opts = None
    try:
        opts = normalize(**options)
        report, models, lines, kind = structure.read(data, fmt, limits)
        atoms = structure.pick_model(models, opts['model'])
        exp = structure.experiment(lines, kind)
        scene = scene_mod.build(atoms, kind, opts, exp)
        prov = _provenance(data, opts)
        svg = render.draw(scene, prov)
        return _drawn_report(scene, prov, render.scene_sha256(scene)), svg
    except Refusal as r:
        return _refused(data, r, opts), None


def make_file(path, fmt=None, limits=None, **options):
    cap = (limits or {}).get('max_bytes', DEFAULT_LIMITS['max_bytes'])
    with open(path, 'rb') as f:
        data = f.read(cap + 1)
    return make(data, fmt, limits=limits, **options)


def _first_difference(a, b):
    keys = sorted(set(a) | set(b))
    return [k for k in keys if canonical(a.get(k)) != canonical(b.get(k))]


def verify(svg, data, fmt=None, limits=None):
    """
    Checks a figure against the structure it was drawn from: the hash it declares is the hash of the scene it holds, the
    scene is what this tool draws from the structure with the options recorded in it, and the file is the same bytes.
    """
    if not isinstance(svg, (bytes, bytearray)) or not isinstance(data, (bytes, bytearray)):
        raise TypeError('svg and data must be bytes')
    svg, data = bytes(svg), bytes(data)
    emb = render.read_embedded(svg)
    if emb is None:
        return _refused(data, Refusal('not-a-figure'))
    prov, scene, declared = emb
    if render.scene_sha256(scene) != declared:
        return _differs(data, 'declared-hash', ['scene'])
    opts = scene.get('options')
    if not isinstance(opts, dict):
        return _refused(data, Refusal('not-a-figure'))
    # Options that this tool would refuse to read cannot be the options of a figure that it drew.
    try:
        normalize(**opts)
    except (Refusal, TypeError):
        return _refused(data, Refusal('not-a-figure'))
    again, svg2 = make(data, fmt, limits=limits, **opts)
    if again['verdict'] != 'drawn':
        return {'verdict': 'refused', 'problems': again['problems'], 'provenance': again['provenance']}
    if canonical(again['scene']) != canonical(scene):
        return _differs(data, 'scene', _first_difference(scene, again['scene']))
    if prov != again['provenance']:
        return _differs(data, 'provenance', _first_difference(prov, again['provenance']))
    if svg2 != svg:
        return _differs(data, 'text', [])
    return {'verdict': 'verified', 'scene_sha256': declared, 'problems': [], 'provenance': again['provenance']}


def _differs(data, what, keys):
    out = _refused(data, Refusal('figure-differs', what=what, keys=keys[:12]))
    out['verdict'] = 'differs'
    return out
