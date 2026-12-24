"""
The fault exercise. I made 160 changes to the package by hand, each one in one place: a cutoff, a list value, a sign, a
comparison made exclusive, a term left out. The tests are run on a copy with that one change, and the fault is caught when
a test fails or errors. Before the tests run, the copy writes its own fixture files and its own stored hash of the rules from
the changed code, so that a change cannot be caught only because a stored file or a stored hash no longer matches: a test of
the behaviour has to fail. The tests of the time and of the README are left out, because they measure a machine and a text.
Run it from the root of the repository, with the interpreter that runs the tests and with structure-check importable:

    python scripts/fault_exercise.py faults.json            # all faults, eight at a time
    python scripts/fault_exercise.py faults.json 3 17 40    # only the faults with these numbers

It prints one line for each fault (caught, SURVIVED, NOMATCH when the place is not in the source any more, TIMEOUT) and the
count of each.

Three more changes that I tried leave every result as it was, and each is left out of the list because it differs from the
original only when two numbers that were worked out in floating point are exactly equal, which no input gives:

  - view.py, the least spread of a plane (`<` made `<=`): the spread has to be exactly 0.1 A.
  - view.py, the gap of two axes of the spread (`<=` made `<`): the difference of two eigenvalues has to be exactly 0.01 of the largest.
  - view.py, the gap of the two axes across the viewing axis (`<=` made `<`): the same, for the axes that lie across it.

MIT licence.
"""
import collections
import concurrent.futures
import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LEFT_OUT = ('test_budget.py', 'test_readme.py')
WORKERS = 8

# (file of the package, the text to change, the text to put in its place, what the fault is)
F = [
    # rules.py
    ('rules.py', "STICK = {'tolerance': 0.4, 'minimum': 0.5}", "STICK = {'tolerance': 0.5, 'minimum': 0.5}", 'the stick tolerance 0.5'),
    ('rules.py', "STICK = {'tolerance': 0.4, 'minimum': 0.5}", "STICK = {'tolerance': 0.4, 'minimum': 0.4}", 'the shortest stick 0.4'),
    ('rules.py', "    'max_measures': 12,", "    'max_measures': 13,", 'the measurement limit 13'),
    ('rules.py', "    'max_show': 24,", "    'max_show': 25,", 'the limit of shown residues 25'),
    ('rules.py', "    'max_plane_atoms': 8,", "    'max_plane_atoms': 9,", 'the plane atom limit 9'),
    ('rules.py', "    'max_metrics': 6,", "    'max_metrics': 7,", 'the metric limit 7'),
    ('rules.py', "    'max_title': 80,", "    'max_title': 81,", 'the title limit 81'),
    ('rules.py', "    'max_drawn_atoms': 1000,", "    'max_drawn_atoms': 1001,", 'the drawn atom limit 1001'),
    ('rules.py', "    'tie': 0.01,", "    'tie': 0.02,", 'the tie of two heights 0.02'),
    ('rules.py', "    'eigen_gap': 0.01,", "    'eigen_gap': 0.02,", 'the gap of two axes 0.02'),
    ('rules.py', "    'min_axis': 0.5,", "    'min_axis': 0.6,", 'the shortest axis 0.6'),
    ('rules.py', "    'plane_spread': 0.1,", "    'plane_spread': 0.2,", 'the least spread of a plane 0.2'),
    ('rules.py', "    'matrix_decimals': 9,", "    'matrix_decimals': 8,", 'the matrix written with 8 decimals'),
    ('rules.py', "HYDROGEN = ('H', 'D')", "HYDROGEN = ('H',)", 'deuterium is kept'),
    ('rules.py', "    'FE': (1.32,", "    'FE': (1.42,", 'the radius of iron 1.42'),
    ('rules.py', "    'N': (0.71,", "    'N': (0.81,", 'the radius of nitrogen 0.81'),
    ('rules.py', "    'C': (0.76,", "    'C': (0.86,", 'the radius of carbon 0.86'),
    ('rules.py', "    'S': (1.05,", "    'S': (1.15,", 'the radius of sulfur 1.15'),
    ('rules.py', "    'width': 760,", "    'width': 770,", 'the canvas 770 wide'),
    ('rules.py', "    'wrap': 100,", "    'wrap': 90,", 'lines wrapped at 90'),
    ('rules.py', "    'radius_factor': 0.35,", "    'radius_factor': 0.4,", 'the atom radius factor 0.4'),
    ('rules.py', "    'max_scale': 60.0,", "    'max_scale': 50.0,", 'the largest scale 50'),
    ('rules.py', "    'min_radius': 1.5,", "    'min_radius': 2.0,", 'the smallest atom radius 2'),
    ('rules.py', "    'label_offset': 14.0,", "    'label_offset': 15.0,", 'the label offset 15'),
    ('rules.py', "    'figure_height': 440,", "    'figure_height': 450,", 'the figure 450 high'),
    ('rules.py', "SVG_DECIMALS = 2", "SVG_DECIMALS = 3", 'three decimals in the drawing'),
    ('rules.py', "ALTLOCS = ('refuse', 'first')", "ALTLOCS = ('refuse', 'first', 'all')", 'an alternate rule that does not exist'),
    ('rules.py', "VERSION = '1.0.0'", "VERSION = '1.0.1'", 'the version differs from the metadata'),
    ('rules.py', "'light': {'background': '#ffffff', 'text': '#1a1a1a', 'muted': '#4d4d4d', 'measure': '#c2185b'", "'light': {'background': '#fffffe', 'text': '#1a1a1a', 'muted': '#4d4d4d', 'measure': '#c2185b'", 'the light background'),
    ('rules.py', "    'FE': (1.32, '#c0561d', '#f08a52'),", "    'FE': (1.32, '#c0561e', '#f08a52'),", 'the colour of iron'),
    # report.py
    ('report.py', "sort_keys=True, separators=(',', ':'), ensure_ascii=True", "sort_keys=False, separators=(',', ':'), ensure_ascii=True", 'keys of the canonical form not sorted'),
    ('report.py', "sort_keys=True, separators=(',', ':'), ensure_ascii=True", "sort_keys=True, separators=(', ', ': '), ensure_ascii=True", 'spaces in the canonical form'),
    ('report.py', "'noise': rules.NOISE,", "", 'the measured noise is not in the hash of the rules'),
    ('report.py', "'not_done': rules.NOT_DONE,", "", 'the list of what is not done is not in the hash of the rules'),
    # structure.py
    ('structure.py', "(-?[0-9]{1,8})([A-Za-z]?):([A-Za-z0-9]{1,5}):", "([0-9]{1,8})([A-Za-z]?):([A-Za-z0-9]{1,5}):", 'a negative residue number is refused'),
    ('structure.py', "    rid, _, name = text.rpartition(':')", "    rid, _, name = text.partition(':')", 'the selector split at the first colon'),
    ('structure.py', "if m and m[0].model == model:", "if m and m[0].model != model:", 'the model that was not asked for'),
    ('structure.py', "        return models[0]\n", "        return models[-1]\n", 'the last model by default'),
    ('structure.py', "        if number is None:\n            number = label\n", "        if number is None:\n            number = ''\n", 'the label number is not used'),
    ('structure.py', "return '%s:%s%s:%s' % (chain, '' if number is None else number, ins, atom.res_name)", "return '%s:%s:%s' % (chain, '' if number is None else number, atom.res_name)", 'the insertion code left out of the residue id'),
    ('structure.py', "chain, label, number, ins = k[0], k[1], k[2], k[3]", "chain, label, number, ins = k[1], k[1], k[2], k[3]", 'the label sequence number in place of the chain'),
    ('structure.py', "position = a.key[:-2]", "position = a.key[:-1]", 'the alternate letter makes a residue'),
    ('structure.py', "    return atom.key[-2]", "    return atom.key[-1]", 'the alternate letter taken as the atom name'),
    ('structure.py', "while step < 10 ** 6 and g % (step * 10) == 0:", "while step < 10 ** 3 and g % (step * 10) == 0:", 'the step of the digits cut at a thousandth'),
    ('structure.py', "    if g == 0:\n        return 1000", "    if g == 0:\n        return 1", 'all coordinates zero taken as written exactly'),
    ('structure.py', "c = math.isqrt(3 * step * step) + 1", "c = math.isqrt(2 * step * step) + 1", 'the bound with the square root of two'),
    ('structure.py', "return (c + 500 + 999) // 1000", "return (c + 999) // 1000", 'the printed rounding left out of the bound'),
    ('structure.py', "return (c + 500 + 999) // 1000", "return (c + 500) // 1000", 'the bound rounded down'),
    ('structure.py', "methods.append(str(r['method']).upper())", "methods.append(str(r['method']))", 'the method is not put in capitals'),
    ('structure.py', "min(resolution)[1] if resolution else None", "max(resolution)[1] if resolution else None", 'the largest resolution'),
    ('structure.py', "if _known(v) and _NUMBER.fullmatch(v):", "if _known(v) and _NUMBER.match(v):", 'a number followed by text is read'),
    ('structure.py', "    return v is not None and v not in _UNKNOWN", "    return v is not None", 'a question mark is a value'),
    ('structure.py', "            if tags is not None and not values:\n                tags.append(value.lower())", "            if tags is not None:\n                tags.append(value.lower())", 'a tag after the values is a column of the loop'),
    ('structure.py', "if line.startswith('EXPDTA    '):", "if line.startswith('EXPDTA   '):", 'the method record found by a shorter key'),
    ('structure.py', "methods.extend(m.strip().upper() for m in line[10:].split(';') if m.strip())", "methods.append(line[10:].strip().upper())", 'a list of methods read as one'),
    ('structure.py', "'dpi': min(dpi)[1] if dpi else None", "'dpi': max(dpi)[1] if dpi else None", 'the largest precision index'),
    # scene.py
    ('scene.py', "    return (v + 500) // 1000\n", "    return v // 1000\n", 'a coordinate rounded down'),
    ('scene.py', "    return (v + 500) // 1000\n", "    return (v + 499) // 1000\n", 'a coordinate rounded half down'),
    ('scene.py', "    return (math.isqrt(d2) + 500) // 1000", "    return math.isqrt(d2) // 1000", 'a distance rounded down'),
    ('scene.py', "    return (math.isqrt(d2) + 500) // 1000", "    return (math.isqrt(d2) + 499) // 1000", 'a distance rounded half down'),
    ('scene.py', "    d2 = (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2\n    return", "    d2 = (a.x - b.x) ** 2 + (a.y - b.y) ** 2\n    return", 'the z term left out of the distance'),
    ('scene.py', "    return (math.isqrt(d2) + 500) // 1000", "    return (round(math.sqrt(d2)) + 500) // 1000", 'a distance from a float square root'),
    ('scene.py', "if 'THEORETICAL' not in m]", "if m]", 'a theoretical model counts as an experiment'),
    ('scene.py', "        if experimental:\n            raise Refusal('source-conflict'", "        if methods:\n            raise Refusal('source-conflict'", 'a theoretical file cannot be called predicted'),
    ('scene.py', "        kind = 'experimental'", "        kind = 'theoretical model'", 'every method is named theoretical'),
    ('scene.py', "        if confidence is None:\n            raise Refusal('bad-option', option='confidence'", "        if False:\n            raise Refusal('bad-option', option='confidence'", 'a predicted structure without a named confidence'),
    ('scene.py', "    if confidence is not None or metrics:\n        raise Refusal('bad-option'", "    if False:\n        raise Refusal('bad-option'", 'a confidence given for a file that records an experiment'),
    ('scene.py', "'resolution': exp['resolution'], 'dpi': exp['dpi'], 'column': 'B'", "'resolution': None, 'dpi': exp['dpi'], 'column': 'B'", 'the resolution is not kept'),
    ('scene.py', "            if lo * lo <= d2 <= limit * limit:", "            if lo * lo < d2 < limit * limit:", 'the stick limits made exclusive'),
    ('scene.py', "            if a['rid'] != b['rid']:\n                continue", "            if False:\n                continue", 'sticks between residues'),
    ('scene.py', "            limit = radius[a['element']] + radius[b['element']] + tol", "            limit = radius[a['element']] + radius[b['element']]", 'the stick tolerance left out'),
    ('scene.py', "    if alts and opts['altloc'] == 'refuse':", "    if alts:", 'alternate locations always refused'),
    ('scene.py', "if letters and opts['altloc'] == 'first':", "if letters and opts['altloc'] == 'refuse':", 'the choice of the alternate rule turned round'),
    ('scene.py', "        letters = sorted({a.alt for a in members if a.alt})", "        letters = sorted({a.alt for a in members if a.alt}, reverse=True)", 'the last letter is the first'),
    ('scene.py', "kept[rid] = [a for a in members if a.alt in ('', letters[0])]", "kept[rid] = [a for a in members if a.alt == letters[0]]", 'atoms without a letter are dropped'),
    ('scene.py', "left_alt += len(members) - len(kept[rid])", "left_alt += 0", 'left out alternate atoms not counted'),
    ('scene.py', "            if hydrogen and ident not in pinned:", "            if hydrogen:", 'a measured hydrogen is left out'),
    ('scene.py', "            if hydrogen and ident not in pinned:", "            if False:", 'hydrogens are drawn'),
    ('scene.py', "                left_h += 1\n", "                left_h += 0\n", 'left out hydrogens not counted'),
    ('scene.py', "    if len(drawn) > rules.LIMITS['max_drawn_atoms']:", "    if len(drawn) >= rules.LIMITS['max_drawn_atoms']:", 'the drawn atom limit made exclusive'),
    ('scene.py', "    drawn.sort(key=lambda d: d['id'])\n", "", 'drawn atoms in the order of the file'),
    ('scene.py', "        if len(by_id[rid]) > 1:\n            raise Refusal('atom-ambiguous'", "        if len(by_id[rid]) > 2:\n            raise Refusal('atom-ambiguous'", 'two residues with one name accepted'),
    ('scene.py', "            if len(members) > 1:\n                raise Refusal('atom-ambiguous'", "            if len(members) > 2:\n                raise Refusal('atom-ambiguous'", 'two atoms with one name accepted'),
    ('scene.py', "        if rid not in by_id:\n            raise Refusal('residue-not-found', residue=rid)", "        if False:\n            raise Refusal('residue-not-found', residue=rid)", 'a residue to show that is not there'),
    ('scene.py', "'other_residues': len(atoms) - sum(len(by_id[r][0]) for r in shown)", "'other_residues': len(atoms) - len(drawn)", 'atoms of drawn residues counted as other residues'),
    ('scene.py', "    return (milli(d['x']) / 1000.0, milli(d['y']) / 1000.0, milli(d['z']) / 1000.0)", "    return (d['x'] / 1e6, d['y'] / 1e6, d['z'] / 1e6)", 'the view worked out from unrounded coordinates'),
    ('scene.py', "    return None if v is None else _clean(round(float(v), 2))", "    return None if v is None else _clean(round(float(v), 1))", 'B-factors with one decimal'),
    ('scene.py', "    return 0.0 if v == 0.0 else v", "    return v", 'negative zero kept'),
    ('scene.py', "    s = min(c['max_scale'], room_x / (max(xs) - min(xs) + 2 * radius), room_y / (max(ys) - min(ys) + 2 * radius))", "    s = max(c['max_scale'], room_x / (max(xs) - min(xs) + 2 * radius), room_y / (max(ys) - min(ys) + 2 * radius))", 'the largest scale taken'),
    ('scene.py', "room_x / (max(xs) - min(xs) + 2 * radius)", "room_x / (max(xs) - min(xs))", 'the atom radius left out of the room'),
    ('scene.py', "    return round(s, 6)", "    return round(s, 3)", 'the scale kept to three decimals'),
    ('scene.py', "'horizontal': 'largest spread' if fallback else 'first measurement'", "'horizontal': 'first measurement' if fallback else 'largest spread'", 'the horizontal rule named the wrong way round'),
    ('scene.py', "    first = tuple(points[index[measurements[0][k]]] for k in ('a', 'b'))", "    first = tuple(points[index[measurements[-1][k]]] for k in ('a', 'b'))", 'the last measurement sets the horizontal axis'),
    # view.py
    ('view.py', "    n = float(len(points))\n    return tuple(", "    n = float(len(points)) + 1.0\n    return tuple(", 'the centre divided by one more'),
    ('view.py', "for p in points) / n for j in range(3)] for i in range(3)]", "for p in points) / 1.0 for j in range(3)] for i in range(3)]", 'the spread not divided by the count'),
    ('view.py', "    for _ in range(64):", "    for _ in range(1):", 'one sweep of the rotations'),
    ('view.py', "    order = sorted(range(3), key=lambda i: (a[i][i], i))", "    order = sorted(range(3), key=lambda i: (-a[i][i], i))", 'the axes in falling order of spread'),
    ('view.py', "    if math.sqrt(len(points) * max(values[1], 0.0)) < rules.VIEW['plane_spread']:", "    if math.sqrt(len(points) * max(values[2], 0.0)) < rules.VIEW['plane_spread']:", 'the spread of the third axis tested'),
    ('view.py', "    return tuple(vectors[0])\n\n\ndef _top_sign", "    return tuple(vectors[2])\n\n\ndef _top_sign", 'the normal of a plane taken from the axis of most spread'),
    ('view.py', "if abs(h) >= top - rules.VIEW['tie']}", "if abs(h) > top - rules.VIEW['tie']}", 'the tie made exclusive'),
    ('view.py', "    if len(near) == 2:\n", "    if False:\n", 'opposite atoms at one height accepted'),
    ('view.py', "    return 1.0 if True in near else -1.0", "    return -1.0 if True in near else 1.0", 'the sign of the top atom turned round'),
    ('view.py', "        if norm(d) < rules.VIEW['min_axis']:", "        if norm(d) <= rules.VIEW['min_axis']:", 'the shortest axis made exclusive'),
    ('view.py', "    fallback = norm(v) < rules.VIEW['min_axis']", "    fallback = norm(v) <= rules.VIEW['min_axis']", 'the shortest projection made exclusive'),
    ('view.py', "        z = tuple(vectors[0])\n        how = 'least spread'", "        z = tuple(vectors[2])\n        how = 'least spread'", 'the viewing axis of most spread'),
    ('view.py', "        z = unit(d)\n        how = 'axis'\n        free = False", "        z = unit(d)\n        how = 'axis'", 'a viewing axis that may be turned over'),
    ('view.py', "        z = unit(d)\n        how = 'axis'", "        z = unit(minus(axis[0], axis[1]))\n        how = 'axis'", 'the viewer on the side of the first atom'),
    ('view.py', "        x = tuple(fvectors[2])\n", "        x = tuple(fvectors[0])\n", 'the horizontal axis of least spread across the viewing axis'),
    ('view.py', "    y = cross(z, x)\n    if free:", "    y = cross(x, z)\n    if free:", 'a left handed frame'),
    ('view.py', "        if _top_sign(heights, 'horizontal axis') < 0:", "        if _top_sign(heights, 'horizontal axis') > 0:", 'the farthest atom put below'),
    ('view.py', "        heights = [dot(minus(p, centre), y) for p in points]", "        heights = [dot(minus(p, centre), x) for p in points]", 'heights measured along the horizontal axis'),
    ('view.py', "        sign = _top_sign([dot(r, x) for r in flat], 'vertical axis')", "        sign = 1.0", 'the sign of the fallback axis fixed'),
    # render.py
    ('render.py', "    return '%s%d.%03d' % ('-' if m < 0 else '', abs(m) // 1000, abs(m) % 1000)", "    return '%s%d.%03d' % ('-' if m < 0 else '', abs(m) // 1000, m % 1000)", 'a negative value written with a wrong fraction'),
    ('render.py', "    return t[1:] if t.startswith('-') and float(t) == 0.0 else t", "    return t", 'negative zero written'),
    ('render.py', ".replace('<', '&lt;').replace('>', '&gt;').replace('\"', '&quot;')", ".replace('<', '&lt;').replace('>', '&gt;')", 'a quote is not escaped'),
    ('render.py', "    return text.replace('&lt;', '<').replace('&gt;', '>').replace('&quot;', '\"').replace('&amp;', '&')", "    return text.replace('&amp;', '&').replace('&lt;', '<').replace('&gt;', '>').replace('&quot;', '\"')", 'text unescaped in the wrong order'),
    ('render.py', "        if line and len(line) + 1 + len(word) > width:", "        if line and len(line) + 1 + len(word) >= width:", 'a line wrapped one character early'),
    ('render.py', "    label = 'B-factors' if s['kind'] != 'predicted' else s['column']", "    label = 'B-factors'", 'the name of the column of a predicted structure'),
    ('render.py', "    unit = (' %s%s' % (_ANGSTROM, _SQUARED)) if s['kind'] != 'predicted' else ''", "    unit = (' %s%s' % (_ANGSTROM, _SQUARED))", 'a unit for a confidence'),
    ('render.py', "    return '%.2f' % v if v is not None else 'not recorded'", "    return '%.2f' % v if v is not None else '0.00'", 'a value that is not recorded written as zero'),
    ('render.py', "scene['renderer']['rules_sha256'][:12]", "scene['renderer']['rules_sha256'][:11]", 'the hash of the rules cut short'),
    ('render.py', "        radius.append(max(base * c['radius_factor'] * scale, c['min_radius']))", "        radius.append(min(base * c['radius_factor'] * scale, c['min_radius']))", 'the smallest radius taken as the largest'),
    ('render.py', "    top = c['title_height'] if scene['options']['title'] else 0", "    top = 0 if scene['options']['title'] else c['title_height']", 'the room for a title the wrong way round'),
    ('render.py', "        return (mid_x + (p[0] - cx) * scale, mid_y - (p[1] - cy) * scale)", "        return (mid_x + (p[0] - cx) * scale, mid_y + (p[1] - cy) * scale)", 'the picture upside down'),
    ('render.py', "    items.sort()", "    items.sort(reverse=True)", 'the near atoms painted first'),
    ('render.py', "        items.append((round((pos[i][2] + pos[j][2]) / 2.0, 6), 0, k))", "        items.append((round(max(pos[i][2], pos[j][2]), 6), 0, k))", 'a stick painted at the depth of its nearer end'),
    ('render.py', "        if ny > 0:\n            nx, ny = -nx, -ny", "        if ny < 0:\n            nx, ny = -nx, -ny", 'the label below the line'),
    ('render.py', "            if names[ident] not in named:", "            if True:", 'an atom named twice'),
    ('render.py', "    height = int(y + 10)", "    height = int(y)", 'no room under the caption'),
    ('render.py', "'data-scene-sha256=\"%s\">' % (c['width'], height, c['width'], height, digest))", "'data-scene-sha256=\"%s\">' % (c['width'], height, c['width'], height, digest[:63] + '0'))", 'a hash that is not the hash of the scene'),
    ('render.py', "        lines = measurement_lines(scene, m, digest[:12])", "        lines = measurement_lines(scene, m, digest[:11])", 'the hash beside a distance cut short'),
    ('render.py', "    return text.replace('height=\"HEIGHT\"', 'height=\"%d\"' % height).encode('ascii')", "    return text.replace('height=\"HEIGHT\"', 'height=\"%d\"' % (height + 1)).encode('ascii')", 'the background one pixel too high'),
    # api.py
    ('api.py', "    if model is not None and (isinstance(model, bool) or not isinstance(model, int) or model < 1):", "    if model is not None and (not isinstance(model, int) or model < 1):", 'true is a model number'),
    ('api.py', "    if model is not None and (isinstance(model, bool) or not isinstance(model, int) or model < 1):", "    if model is not None and (isinstance(model, bool) or not isinstance(model, int) or model < 0):", 'model zero accepted'),
    ('api.py', "    if len(pairs) > lim['max_measures']", "    if len(pairs) >= lim['max_measures']", 'the measurement limit made exclusive'),
    ('api.py', "or len(show) > lim['max_show']", "or len(show) >= lim['max_show']", 'the limit of shown residues made exclusive'),
    ('api.py', "or len(plane) > lim['max_plane_atoms']", "or len(plane) >= lim['max_plane_atoms']", 'the plane atom limit made exclusive'),
    ('api.py', "or len(metrics) > lim['max_metrics']", "or len(metrics) >= lim['max_metrics']", 'the metric limit made exclusive'),
    ('api.py', "len(title) > lim['max_title']", "len(title) >= lim['max_title']", 'the title limit made exclusive'),
    ('api.py', "        if (ra, na) == (rb, nb):", "        if ra == rb:", 'two atoms of one residue are the same atom'),
    ('api.py', "        key = frozenset(((ra, na), (rb, nb)))", "        key = ((ra, na), (rb, nb))", 'a pair asked for the other way round is new'),
    ('api.py', "    if plane and len(plane) < 3:", "    if plane and len(plane) < 2:", 'a plane of two atoms'),
    ('api.py', "    if plane and axis:\n        raise _bad", "    if False:\n        raise _bad", 'a plane and an axis together'),
    ('api.py', "_VALUE = re.compile(r'-?[0-9]{1,6}(\\.[0-9]{1,6})?')", "_VALUE = re.compile(r'-?[0-9]{1,6}(\\.[0-9]{0,6})?')", 'a number that ends in a point'),
    ('api.py', "_TITLE = re.compile(r'[A-Za-z0-9 ,.:;()+/_-]*')", "_TITLE = re.compile(r'[A-Za-z0-9 ,.:;()+/_<>&\"-]*')", 'markup characters allowed in a title'),
    ('api.py', "'input_bytes': len(data), 'parameters_sha256'", "'input_bytes': len(data) + 1, 'parameters_sha256'", 'the size of the input'),
    ('api.py', "'rules_sha256': rules_sha256(), 'structure_check': {'version': sc.VERSION, 'rules_sha256': sc.rules_sha256()},\n        'tool': rules.TOOL", "'structure_check': {'version': sc.VERSION, 'rules_sha256': sc.rules_sha256()},\n        'tool': rules.TOOL", 'the hash of the rules left out of the provenance'),
    ('api.py', "    if render.scene_sha256(scene) != declared:", "    if False:", 'the declared hash is not compared'),
    ('api.py', "    if canonical(again['scene']) != canonical(scene):", "    if False:", 'the scene is not compared'),
    ('api.py', "    if prov != again['provenance']:", "    if False:", 'the provenance is not compared'),
    ('api.py', "    if svg2 != svg:", "    if False:", 'the bytes are not compared'),
    ('api.py', "        normalize(**opts)\n    except (Refusal, TypeError):", "        pass\n    except (Refusal, TypeError):", 'the recorded options are not read'),
    ('api.py', "        return {'verdict': 'refused', 'problems': again['problems'], 'provenance': again['provenance']}", "        return {'verdict': 'verified', 'problems': again['problems'], 'provenance': again['provenance']}", 'a refusal reported as verified'),
    ('api.py', "    out['verdict'] = 'differs'", "    out['verdict'] = 'refused'", 'a difference reported as a refusal'),
    # cli.py
    ('cli.py', "    return EXIT_OK if report['verdict'] in ('drawn', 'verified') else EXIT_REFUSED", "    return EXIT_OK if report['verdict'] in ('drawn', 'verified', 'differs') else EXIT_REFUSED", 'a figure that differs exits with zero'),
    ('cli.py', "        return (stdin or sys.stdin.buffer).read(cap + 1)", "        return (stdin or sys.stdin.buffer).read(cap)", 'standard input cut at the cap'),
    ('cli.py', "        return f.read(cap + 1)", "        return f.read(cap)", 'a file cut at the cap'),
    ('cli.py', "    if svg_out is not None and args.svg:", "    if args.svg:", 'a figure that is not drawn is written'),
    ('cli.py', "        return EXIT_USAGE\n    except SystemExit as e:", "        return EXIT_REFUSED\n    except SystemExit as e:", 'a wrong command exits with one'),
    ('cli.py', "                   metrics=metrics, theme=args.theme, title=args.title)", "                   metrics=metrics, theme='light', title=args.title)", 'the theme of the command line is not used'),
]


def run_one(i):
    name, old, new, what = F[i]
    work = tempfile.mkdtemp(prefix='fault')
    try:
        copy = os.path.join(work, 'copy')
        shutil.copytree(ROOT, copy, ignore=shutil.ignore_patterns('.git', '__pycache__', '*.egg-info', 'dist', 'build'))
        path = os.path.join(copy, 'distance_figure', name)
        with open(path, encoding='utf-8') as f:
            text = f.read()
        if old not in text:
            return i, 'NOMATCH', what
        with open(path, 'w', encoding='utf-8') as f:
            f.write(text.replace(old, new, 1))
        env = dict(os.environ)
        env['PYTHONPATH'] = os.pathsep.join([copy] + [p for p in env.get('PYTHONPATH', '').split(os.pathsep) if p and p != ROOT and p != '.'])
        env['PYTHONDONTWRITEBYTECODE'] = '1'
        env['OMP_NUM_THREADS'] = '1'
        # The copy writes its own stored hash of the rules and its own fixture files from the changed code, so that a stored value
        # that no longer matches does not count as a catch. When the changed code cannot do that, the stored files stay as they are.
        try:
            h = subprocess.run([sys.executable, '-c', 'import distance_figure.report as r; print(r.rules_sha256())'], cwd=copy, env=env,
                               capture_output=True, text=True, timeout=120)
            if h.returncode == 0 and len(h.stdout.strip()) == 64:
                with open(os.path.join(copy, 'tests', 'rules_sha256.txt'), 'w') as f:
                    f.write(h.stdout.strip() + '\n')
            subprocess.run([sys.executable, 'scripts/make_fixtures.py'], cwd=copy, env=env, capture_output=True, text=True, timeout=300)
        except subprocess.TimeoutExpired:
            pass
        tests = sorted('tests.' + n[:-3] for n in os.listdir(os.path.join(copy, 'tests'))
                       if n.startswith('test_') and n.endswith('.py') and n not in LEFT_OUT)
        try:
            p = subprocess.run([sys.executable, '-m', 'unittest', '-f'] + tests, cwd=copy, env=env, capture_output=True, text=True, timeout=900)
        except subprocess.TimeoutExpired:
            return i, 'TIMEOUT', what
        if p.returncode == 0:
            return i, 'SURVIVED', what
        first = [line for line in p.stderr.splitlines() if line.startswith(('FAIL:', 'ERROR:'))][:1]
        return i, 'caught', what + ' | ' + (first[0] if first else p.stderr.strip().splitlines()[-1][:100])
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main(argv):
    out = argv[1]
    only = [int(a) for a in argv[2:]] or range(len(F))
    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as pool:
        for i, verdict, what in pool.map(run_one, only):
            results[i] = (verdict, what)
            print(i, verdict, '|', what, flush=True)
    with open(out, 'w', encoding='utf-8') as f:
        json.dump({str(k): v for k, v in results.items()}, f, indent=1)
    print(dict(collections.Counter(v for v, _ in results.values())), 'of', len(results))


if __name__ == '__main__':
    main(sys.argv)
