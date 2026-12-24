"""
The structure side of a run: the file is read by the strict reader of structure-check, one model is taken, the residues
of the figure are found by name, the alternate-location rule is applied, and the few facts that the file records about
its experiment are read. Nothing is repaired or guessed: a name that does not match one atom is a refusal. MIT licence.
"""
import math
import re

import structure_check as sc
from structure_check.cif import _tokens

from . import rules
from .errors import Refusal

_ATOM = re.compile(r"([A-Za-z0-9]{0,8}):(-?[0-9]{1,8})([A-Za-z]?):([A-Za-z0-9]{1,5}):([A-Za-z0-9'*]{1,6})")
_RESIDUE = re.compile(r"([A-Za-z0-9]{0,8}):(-?[0-9]{1,8})([A-Za-z]?):([A-Za-z0-9]{1,5})")
_WANTED = ('_exptl', '_refine', '_em_3d_reconstruction')
_UNKNOWN = ('?', '.')
_NUMBER = re.compile(r'[0-9]{1,3}(\.[0-9]{1,4})?')
_PDB_RESOLUTION = re.compile(r'REMARK   2 RESOLUTION\.\s+([0-9]{1,3}\.[0-9]{1,4}) ANGSTROMS')


def parse_atom(text, option):
    """(residue id, atom name) of CHAIN:NUMBER[INSERTION]:RESIDUE:ATOM."""
    if not isinstance(text, str) or not _ATOM.fullmatch(text):
        raise Refusal('bad-selector', option=option, value=str(text)[:40], reason='use CHAIN:NUMBER:RESIDUE:ATOM, as in A:602:LIG:N11')
    rid, _, name = text.rpartition(':')
    return rid, name


def parse_residue(text, option):
    if not isinstance(text, str) or not _RESIDUE.fullmatch(text):
        raise Refusal('bad-selector', option=option, value=str(text)[:40], reason='use CHAIN:NUMBER:RESIDUE, as in A:602:LIG')
    return text


def read(data, fmt, limits):
    """(structure report, models, lines, format). A file that the reader refuses is refused here."""
    try:
        report, models = sc.analyze(data, fmt, limits)
    except ValueError as e:
        raise Refusal('bad-option', option='structure_limits', reason=str(e))
    if models is None:
        codes = []
        for p in report.get('problems', ()):
            if p.get('code') not in codes:
                codes.append(p.get('code'))
        raise Refusal('structure-refused', problems=report['problem_count'], codes=codes[:6])
    kind = report['format']
    lines = data.decode('ascii').replace('\r', '').split('\n')
    return report, models, lines, kind


def pick_model(models, model):
    """The atoms of the model asked for, or of the first model of the file."""
    if model is None:
        return models[0]
    for m in models:
        if m and m[0].model == model:
            return m
    raise Refusal('model-not-found', model=model, models=[m[0].model for m in models if m][:20])


def residue_id(atom, fmt):
    k = atom.key
    if fmt == 'pdb':
        chain, number, ins = k[0], k[1], k[2]
    else:
        chain, label, number, ins = k[0], k[1], k[2], k[3]
        if number is None:
            number = label
    return '%s:%s%s:%s' % (chain, '' if number is None else number, ins, atom.res_name)


def atom_name(atom):
    return atom.key[-2]


def groups(atoms, fmt):
    """{residue id: [atoms]} for the atoms of one model. Two residues with one id are kept apart in a list of lists."""
    found = {}
    for a in atoms:
        position = a.key[:-2]
        found.setdefault((residue_id(a, fmt), position), []).append(a)
    by_id = {}
    for (rid, _), members in found.items():
        by_id.setdefault(rid, []).append(members)
    return by_id


def coordinate_step(atoms):
    """
    The coarsest rounding that the written coordinates of the model allow, in micro-Angstrom: the largest power of ten, at
    most 10**6, that divides every coordinate. A file whose coordinates all end in zero at the thousandth place is taken as
    rounded to a coarser step, which makes the bound larger and never smaller.
    """
    g = 0
    for a in atoms:
        g = math.gcd(g, math.gcd(abs(a.x), math.gcd(abs(a.y), abs(a.z))))
    if g == 0:
        return 1000
    step = 1
    while step < 10 ** 6 and g % (step * 10) == 0:
        step *= 10
    return step


def bound_milli(step):
    """
    The bound of a printed distance in thousandths of Angstrom, rounded up: sqrt(3) times the step of the written
    coordinates (the exact distance of the written points against the one of the unrounded points) and half a thousandth
    more for the rounding of the printed number itself.
    """
    c = math.isqrt(3 * step * step) + 1
    return (c + 500 + 999) // 1000


def _known(v):
    return v is not None and v not in _UNKNOWN


def _categories(lines):
    found = {}
    tags, values, pending = None, [], None

    def put(category, row):
        if category in _WANTED:
            found.setdefault(category, []).append(row)

    def close():
        nonlocal tags, values
        if tags:
            names = [t.partition('.') for t in tags]
            for start in range(0, len(values) - len(tags) + 1, len(tags)):
                put(names[0][0], {n[2]: values[start + i] for i, n in enumerate(names)})
        tags, values = None, []

    singles = {}
    for kind, value, _ in _tokens(lines, lambda *a, **k: None):
        if kind == 'data':
            close()
        elif kind == 'loop':
            close()
            tags = []
        elif kind == 'tag':
            if tags is not None and not values:
                tags.append(value.lower())
            else:
                close()
                pending = value.lower()
        elif tags is not None:
            values.append(value)
        elif pending is not None:
            category, _, item = pending.partition('.')
            singles.setdefault(category, {})[item] = value
            pending = None
    close()
    for category, row in singles.items():
        put(category, row)
    return found


def _numbers(rows, item):
    """The values of an item that are numbers, as (value, text as written)."""
    out = []
    for r in rows:
        v = r.get(item)
        if _known(v) and _NUMBER.fullmatch(v):
            out.append((float(v), v))
    return out


def experiment(lines, fmt):
    """{'methods': [..] or None, 'resolution': text or None, 'dpi': text or None}, as the file writes them."""
    methods, resolution, dpi = [], [], []
    if fmt == 'mmcif':
        cats = _categories(lines)
        for r in cats.get('_exptl', ()):
            if _known(r.get('method')):
                methods.append(str(r['method']).upper())
        resolution = _numbers(cats.get('_refine', ()), 'ls_d_res_high') or _numbers(cats.get('_em_3d_reconstruction', ()), 'resolution')
        dpi = _numbers(cats.get('_refine', ()), 'pdbx_overall_su_r_blow_dpi')
    else:
        for line in lines:
            if line.startswith('EXPDTA    '):
                methods.extend(m.strip().upper() for m in line[10:].split(';') if m.strip())
            m = _PDB_RESOLUTION.match(line)
            if m:
                resolution.append((float(m.group(1)), m.group(1)))
    return {'methods': sorted(set(methods)) or None, 'resolution': min(resolution)[1] if resolution else None,
            'dpi': min(dpi)[1] if dpi else None}
