"""Paths and small functions shared by the tests."""
import json
import os

import distance_figure as df
from distance_figure import api, scene, structure
from . import synth

HERE = os.path.dirname(os.path.abspath(__file__))
FIX = os.path.join(HERE, 'fixtures')
ENTRY = os.path.join(HERE, 'data', '9BV6.cif')
BASE = {'measure': [['C:601:HEM:FE', 'D:602:LIG:N1']], 'axis': ['C:601:HEM:NA', 'C:601:HEM:NC']}


def fixture(path):
    with open(os.path.join(FIX, path), 'rb') as f:
        return f.read()


def entry():
    with open(ENTRY, 'rb') as f:
        return f.read()


def reference():
    with open(os.path.join(HERE, 'reference', 'gemmi.json')) as f:
        return json.load(f)


def expected():
    with open(os.path.join(FIX, 'expected.json')) as f:
        return json.load(f)


def options(**kw):
    out = json.loads(json.dumps(BASE))
    out.update(kw)
    return out


def drawn(data, **kw):
    """(report, svg) of a run that must be drawn."""
    if isinstance(data, str):
        data = data.encode('ascii')
    report, svg = df.make(data, **options(**kw))
    assert report['verdict'] == 'drawn', report['problems']
    return report, svg


def refused(data, **kw):
    """The code of a run that must be refused."""
    if isinstance(data, str):
        data = data.encode('ascii')
    report, svg = df.make(data, **options(**kw))
    assert report['verdict'] == 'refused' and svg is None, report['verdict']
    return report['problems'][0]['code']


def pairs_of(data, pairs, model=None, altloc='first'):
    """
    The measurements of the pairs of atoms as the tool selects them, with no view chosen: a list of the thousandths of
    Angstrom, the B-factors and the occupancies. This is the part of a run that decides every printed number.
    """
    opts = api.normalize(measure=pairs, model=model, altloc=altloc)
    report, models, lines, kind = structure.read(data, None, None)
    atoms = structure.pick_model(models, opts['model'])
    exp = structure.experiment(lines, kind)
    return scene.select(atoms, kind, opts, exp)


def screen_px(report):
    """The positions of the drawn atoms on the screen, in pixels from the middle of their box."""
    pos = scene.project(report['scene'])
    xs, ys = [p[0] for p in pos], [p[1] for p in pos]
    cx, cy = (min(xs) + max(xs)) / 2.0, (min(ys) + max(ys)) / 2.0
    s = report['scene']['view']['scale']
    return {a['id']: ((p[0] - cx) * s, (p[1] - cy) * s) for a, p in zip(report['scene']['atoms'], pos)}


def px_difference(a, b):
    """The largest difference in pixels between two sets of screen positions of the same atoms."""
    assert set(a) == set(b)
    return max(max(abs(a[k][0] - b[k][0]), abs(a[k][1] - b[k][1])) for k in a)


def pocket_cif(**kw):
    return synth.cif_text(synth.pocket(**kw))


def svg_texts(svg, group):
    """The lines of text of a group of the figure (table, caption, measurements, atom-names) as characters."""
    import xml.etree.ElementTree as ET
    root = ET.fromstring(svg)
    ns = '{http://www.w3.org/2000/svg}'
    for g in root.iter(ns + 'g'):
        if g.get('id') == group:
            return [t.text for t in g.iter(ns + 'text')]
    raise AssertionError(group)
