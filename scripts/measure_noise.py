"""
Measures how far the figure moves when the same made-up complex is turned by a random rotation and moved, and the file is
written again with three decimals. The coordinates are rounded again by the writer, so the view found from them moves a
little. The largest movement of any atom on the screen, in pixels, over the seeds 0 to 299, is what rules.NOISE records
for each way of choosing the viewing axis. Run it from the root of the repository:

    python scripts/measure_noise.py

A test repeats the first hundred seeds and requires that none of them goes beyond the recorded number. MIT licence.
"""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import distance_figure as df   # noqa: E402
from tests import helpers, synth   # noqa: E402

HEME_PLANE = ['C:601:HEM:NA', 'C:601:HEM:NB', 'C:601:HEM:NC', 'C:601:HEM:ND']
SHOW = ['C:601:HEM', 'D:602:LIG', 'A:2:ALA']
MODES = {
    'least_spread': {},
    'plane': {'plane': HEME_PLANE},
    'axis': {'axis': ['C:601:HEM:NA', 'C:601:HEM:NC']},
}
SEEDS = 300


def options(extra):
    out = {'measure': [['C:601:HEM:FE', 'D:602:LIG:N1'], ['C:601:HEM:FE', 'C:601:HEM:NA']], 'show': SHOW}
    out.update(extra)
    return out


def measure(seeds=SEEDS):
    atoms = synth.pocket()
    data = synth.cif_text(atoms).encode('ascii')
    worst = {}
    for name, extra in MODES.items():
        base, _ = df.make(data, **options(extra))
        assert base['verdict'] == 'drawn', base['problems']
        first = helpers.screen_px(base)
        top = 0.0
        for seed in range(seeds):
            moved = synth.cif_text(synth.rotate(atoms, synth.rotation(seed), shift=(3.0, -7.0, 11.0))).encode('ascii')
            report, _ = df.make(moved, **options(extra))
            assert report['verdict'] == 'drawn', (name, seed, report['problems'])
            top = max(top, helpers.px_difference(first, helpers.screen_px(report)))
        worst[name] = round(top, 3)
    return worst


if __name__ == '__main__':
    print(measure())
