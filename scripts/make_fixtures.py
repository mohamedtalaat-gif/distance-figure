"""
Writes the files of tests/fixtures from the definitions in tests/fixture_list.py, and expected.json with the options, the
mode and the refusal code of every hostile file. A test checks that the stored files match the definitions.

    python scripts/make_fixtures.py
"""
import json
import os
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from tests.fixture_list import HOSTILE, VALID   # noqa: E402

BASE = os.path.join(ROOT, 'tests', 'fixtures')


def _bytes(value):
    return value if isinstance(value, bytes) else value.encode('utf-8')


def main():
    shutil.rmtree(BASE, ignore_errors=True)
    os.makedirs(os.path.join(BASE, 'valid'))
    os.makedirs(os.path.join(BASE, 'hostile'))
    for name, (make, _) in VALID.items():
        with open(os.path.join(BASE, 'valid', name), 'wb') as f:
            f.write(_bytes(make()))
    expected = {}
    for name, case in HOSTILE.items():
        with open(os.path.join(BASE, 'hostile', name), 'wb') as f:
            f.write(_bytes(case['make']()))
        entry = {k: v for k, v in case.items() if k != 'make'}
        expected[name] = entry
    with open(os.path.join(BASE, 'expected.json'), 'w') as f:
        json.dump(expected, f, indent=1, sort_keys=True)
        f.write('\n')
    tested = sum(1 for c in HOSTILE.values() if c['mode'] != 'support')
    print('%d valid files, %d hostile cases' % (len(VALID), tested))


if __name__ == '__main__':
    main()
