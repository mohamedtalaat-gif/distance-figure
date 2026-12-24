"""
The figure: an SVG file drawn from a scene and from nothing else. The same scene gives the same bytes. The file holds no
script, no link and no date; the scene and the provenance are inside it as text, so that the figure can be checked against
the structure later. MIT licence.
"""
import hashlib
import json
import re

from . import rules, scene as scene_mod
from .report import canonical

_ANGSTROM = '\u00c5'
_SQUARED = '\u00b2'
_META = re.compile(r'<metadata id="distance-figure">(.*?)</metadata>', re.S)


def scene_sha256(scene):
    return hashlib.sha256(canonical(scene)).hexdigest()


def milli_text(m):
    """Thousandths of Angstrom as text with three decimals."""
    return '%s%d.%03d' % ('-' if m < 0 else '', abs(m) // 1000, abs(m) % 1000)


def _n(v):
    """A length or a position of the drawing with the decimals of the rules, and no negative zero."""
    t = '%.*f' % (rules.SVG_DECIMALS, v)
    return t[1:] if t.startswith('-') and float(t) == 0.0 else t


def _esc(text):
    """Text for an XML element or attribute, as ASCII."""
    t = text.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;').replace('"', '&quot;')
    return t.encode('ascii', 'xmlcharrefreplace').decode('ascii')


def _unesc(text):
    return text.replace('&lt;', '<').replace('&gt;', '>').replace('&quot;', '"').replace('&amp;', '&')


def _wrap(text, width):
    """Lines of at most `width` characters, broken at spaces. A word longer than the width stands alone."""
    lines, line = [], ''
    for word in text.split(' '):
        if line and len(line) + 1 + len(word) > width:
            lines.append(line)
            line = word
        else:
            line = word if not line else line + ' ' + word
    lines.append(line)
    return lines


def _number(v):
    return '%.2f' % v if v is not None else 'not recorded'


def source_text(scene):
    """The line that says where the coordinates come from, as the file or the options give it."""
    s = scene['source']
    if s['kind'] == 'predicted':
        return 'predicted structure; the B column holds %s' % s['column']
    methods = '; '.join(s['methods']) if s['methods'] else 'not stated in the file'
    res = ('resolution %s %s' % (s['resolution'], _ANGSTROM)) if s['resolution'] else 'resolution not stated in the file'
    return '%s: %s; %s' % (s['kind'], methods, res)


def measurement_lines(scene, m, prefix):
    s = scene['source']
    label = 'B-factors' if s['kind'] != 'predicted' else s['column']
    unit = (' %s%s' % (_ANGSTROM, _SQUARED)) if s['kind'] != 'predicted' else ''
    lines = ['%d  %s - %s   %s %s' % (m['n'], m['a'], m['b'], milli_text(m['distance_milli']), _ANGSTROM),
             'within %s %s of the distance between the unrounded coordinates' % (milli_text(m['bound_milli']), _ANGSTROM),
             source_text(scene),
             '%s %s and %s%s; occupancy %s and %s' % (label, _number(m['b_factor_a']), _number(m['b_factor_b']), unit,
                                                      _number(m['occupancy_a']), _number(m['occupancy_b'])),
             'scene %s' % prefix]
    out = []
    for text in lines:
        out.extend(_wrap(text, rules.CANVAS['wrap']))
    return out


def caption_lines(scene, digest, provenance):
    s, c = scene['source'], scene['counts']
    out = ['Scene SHA-256 %s' % digest,
           '%s %s, rules %s, input %s' % (rules.TOOL, scene['renderer']['version'], scene['renderer']['rules_sha256'][:12],
                                          provenance['input_sha256'][:12])]
    if s['kind'] == 'predicted':
        out.append('Confidence given with the run, not checked: %s' % ('; '.join('%s %s' % (n, v) for n, v in s['metrics']) or 'none given'))
        out.append('Coordinate uncertainty: not estimated here; the B column is a confidence and not a displacement')
    else:
        out.append('Method, resolution, B-factors and occupancies are read from the file as written and not checked. Distances are computed here from the coordinates.')
        if s['dpi']:
            out.append('Coordinate error recorded in the file (diffraction precision index): %s %s, read as written, not computed here' % (s['dpi'], _ANGSTROM))
        else:
            out.append('Coordinate uncertainty: not recorded in the file and not estimated here')
    lo = c['left_out']
    out.append('Drawn: %d of %d atoms of the model (%s). Left out by rule: %d hydrogen atoms, %d atoms of other alternate locations. Skipped: %d.' % (
        c['atoms_drawn'], c['atoms_in_model'], ', '.join(c['residues_shown']), lo['hydrogen'], lo['alternate_location'], c['skipped']))
    wrapped = []
    for line in out:
        wrapped.extend(_wrap(line, rules.CANVAS['wrap']))
    return wrapped


def _text(x, y, text, size, fill, anchor='start', family=None, halo=None, weight=None):
    attrs = 'x="%s" y="%s" font-size="%d" fill="%s" text-anchor="%s" font-family="%s"' % (
        _n(x), _n(y), size, fill, anchor, _esc(family or rules.FONT))
    if weight:
        attrs += ' font-weight="%s"' % weight
    if halo:
        attrs += ' stroke="%s" stroke-width="3" stroke-linejoin="round" paint-order="stroke"' % halo
    return '<text %s>%s</text>' % (attrs, _esc(text))


def draw(scene, provenance):
    """The SVG bytes of a scene. `provenance` is written into the file next to the scene."""
    c = scene['canvas']
    pal = c['palette']
    theme = c['theme']
    digest = scene_sha256(scene)
    pos = scene_mod.project(scene)
    scale = scene['view']['scale']
    xs, ys = [p[0] for p in pos], [p[1] for p in pos]
    cx, cy = (min(xs) + max(xs)) / 2.0, (min(ys) + max(ys)) / 2.0
    top = c['title_height'] if scene['options']['title'] else 0
    mid_x = c['width'] / 2.0
    mid_y = top + c['figure_height'] / 2.0

    def screen(p):
        return (mid_x + (p[0] - cx) * scale, mid_y - (p[1] - cy) * scale)

    pts = [screen(p) for p in pos]
    names = {a['id']: i for i, a in enumerate(scene['atoms'])}
    radius = []
    for a in scene['atoms']:
        base = rules.ELEMENTS[a['element']][0]
        radius.append(max(base * c['radius_factor'] * scale, c['min_radius']))
    # Depths are rounded to a micro-Angstrom so that two depths that are equal in exact arithmetic are equal here, and the order
    # of painting does not depend on the last bits of a float.
    items = []
    for k, (i, j) in enumerate(scene['sticks']):
        items.append((round((pos[i][2] + pos[j][2]) / 2.0, 6), 0, k))
    for i in range(len(scene['atoms'])):
        items.append((round(pos[i][2], 6), 1, i))
    items.sort()

    body = []
    body.append('<rect x="0" y="0" width="%d" height="HEIGHT" fill="%s"/>' % (c['width'], pal['background']))
    if scene['options']['title']:
        body.append(_text(c['margin'] / 2.0, 20, scene['options']['title'], 14, pal['text'], weight='bold'))
    body.append('<g id="atoms">')
    for depth, kind, k in items:
        if kind == 0:
            i, j = scene['sticks'][k]
            body.append('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s" stroke-linecap="round"/>' % (
                _n(pts[i][0]), _n(pts[i][1]), _n(pts[j][0]), _n(pts[j][1]), pal['stick'], _n(c['stick_width'])))
        else:
            a = scene['atoms'][k]
            fill = rules.ELEMENTS[a['element']][1 if theme == 'light' else 2]
            body.append('<circle cx="%s" cy="%s" r="%s" fill="%s" stroke="%s" stroke-width="1"/>' % (
                _n(pts[k][0]), _n(pts[k][1]), _n(radius[k]), fill, pal['outline']))
    body.append('</g>')
    named = []
    for m in scene['measurements']:
        for ident in (m['a'], m['b']):
            if names[ident] not in named:
                named.append(names[ident])
    # Where the labels go is worked out here from the numbers of the scene. A width of text is estimated from its
    # length, because no font is measured; a label that would cover another one is moved down or up in steps.
    taken = []
    atom_labels = []
    for idx in named:
        short = scene['atoms'][idx]['id'].rsplit(':', 1)[-1]
        x = pts[idx][0] + radius[idx] + 3
        y = pts[idx][1] - radius[idx] * 0.5
        atom_labels.append((x, y, short))
        taken.append((x, y - c['label_size'], x + 0.62 * c['label_size'] * len(short), y + 2))
    body.append('<g id="measurements">')
    labels = []
    for m in scene['measurements']:
        i, j = names[m['a']], names[m['b']]
        (x1, y1), (x2, y2) = pts[i], pts[j]
        body.append('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s" stroke-dasharray="6 4"/>' % (
            _n(x1), _n(y1), _n(x2), _n(y2), pal['measure'], _n(c['measure_width'])))
        dx, dy = x2 - x1, y2 - y1
        length = (dx * dx + dy * dy) ** 0.5
        nx, ny = (-dy / length, dx / length) if length > 1e-9 else (0.0, -1.0)
        if ny > 0:
            nx, ny = -nx, -ny
        text = '%d: %s %s' % (m['n'], milli_text(m['distance_milli']), _ANGSTROM)
        half = 0.32 * (c['font_size'] + 1) * len(text)
        lx = (x1 + x2) / 2.0 + nx * c['label_offset']
        ly = (y1 + y2) / 2.0 + ny * c['label_offset'] + 4
        step = c['font_size'] + 5
        for shift in (0, 1, -1, 2, -2, 3, -3, 4, -4):
            box = (lx - half, ly + shift * step - c['font_size'] - 1, lx + half, ly + shift * step + 3)
            if not any(box[0] < t[2] and t[0] < box[2] and box[1] < t[3] and t[1] < box[3] for t in taken):
                break
        taken.append(box)
        labels.append(_text(lx, ly + shift * step, text, c['font_size'] + 1, pal['measure'], anchor='middle', halo=pal['background'], weight='bold'))
    body.extend(labels)
    body.append('</g>')
    body.append('<g id="atom-names">')
    for x, y, short in atom_labels:
        body.append(_text(x, y, short, c['label_size'], pal['text'], halo=pal['background']))
    body.append('</g>')
    y = top + c['figure_height'] + 12
    lh = c['line_height']
    body.append('<g id="table">')
    for m in scene['measurements']:
        lines = measurement_lines(scene, m, digest[:12])
        for k, text in enumerate(lines):
            body.append(_text(c['margin'] / 2.0, y + lh * k, text, c['font_size'], pal['text'] if k == 0 else pal['muted'],
                              family=rules.MONO, weight='bold' if k == 0 else None))
        y += lh * len(lines) + c['row_gap']
    body.append('</g>')
    body.append('<g id="caption">')
    for text in caption_lines(scene, digest, provenance):
        body.append(_text(c['margin'] / 2.0, y, text, c['font_size'] - 1, pal['muted'], family=rules.MONO))
        y += lh
    body.append('</g>')
    height = int(y + 10)
    meta = _esc(json.dumps({'provenance': provenance, 'scene': scene}, sort_keys=True, separators=(',', ':'), ensure_ascii=True))
    head = ('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" '
            'data-scene-sha256="%s">' % (c['width'], height, c['width'], height, digest))
    summary = '; '.join('%s to %s %s %s' % (m['a'], m['b'], milli_text(m['distance_milli']), _ANGSTROM) for m in scene['measurements'])
    doc = [head, '<title>%s</title>' % _esc(scene['options']['title'] or 'distance figure'),
           '<desc>%s</desc>' % _esc(summary),
           '<metadata id="distance-figure">%s</metadata>' % meta]
    doc.extend(body)
    doc.append('</svg>')
    text = '\n'.join(doc) + '\n'
    return text.replace('height="HEIGHT"', 'height="%d"' % height).encode('ascii')


def read_embedded(svg):
    """(provenance, scene, declared hash) from the figure bytes, or None when the file is not a figure of this tool."""
    try:
        text = svg.decode('ascii')
    except UnicodeDecodeError:
        return None
    m = _META.search(text)
    d = re.search(r'data-scene-sha256="([0-9a-f]{64})"', text)
    if not m or not d:
        return None
    try:
        inner = json.loads(_unesc(m.group(1)))
        return inner['provenance'], inner['scene'], d.group(1)
    except (ValueError, KeyError, TypeError):
        return None
