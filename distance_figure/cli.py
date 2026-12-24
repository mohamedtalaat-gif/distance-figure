"""The command line: draw a figure, or check one against its structure. Exit 0 when it is drawn or verified, 1 when it is refused or differs, 2 for a wrong command. MIT licence."""
import argparse
import json
import sys

from . import api, render, rules
from .report import canonical

EXIT_OK, EXIT_REFUSED, EXIT_USAGE = 0, 1, 2


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        raise ValueError(message)


def _parser():
    p = _Parser(prog=rules.TOOL, description='A figure of distances between named atoms, with the experiment method, the '
                'resolution, the B-factors and a hash of the scene beside each distance.')
    p.add_argument('structure', nargs='?', help='a PDB or mmCIF file; - reads standard input')
    p.add_argument('--measure', nargs=2, action='append', metavar=('ATOM', 'ATOM'), default=[],
                   help='a distance between two atoms named CHAIN:NUMBER:RESIDUE:ATOM; repeat for more; the first one sets the horizontal axis')
    p.add_argument('--show', action='append', metavar='RESIDUE', default=[], help='draw a residue that has no measured atom, named CHAIN:NUMBER:RESIDUE')
    p.add_argument('--plane', action='append', metavar='ATOM', default=[], help='look along the normal of the plane of these atoms (at least three)')
    p.add_argument('--axis', nargs=2, metavar=('ATOM', 'ATOM'), default=[], help='look along the line from the first atom to the second, from the side of the second')
    p.add_argument('--model', type=int, default=None, help='the model number; the first model of the file when absent')
    p.add_argument('--altloc', choices=list(rules.ALTLOCS), default='refuse', help='refuse a residue with alternate locations, or keep the first letter of each')
    p.add_argument('--source', choices=list(rules.SOURCES), default='file', help='file: experiment recorded in the file; predicted: a predicted structure')
    p.add_argument('--confidence', default=None, metavar='NAME', help='for a predicted structure: what the B column holds, such as pLDDT')
    p.add_argument('--metric', action='append', metavar='NAME=VALUE', default=[], help='for a predicted structure: a confidence of the run, printed as given and not checked')
    p.add_argument('--theme', choices=list(rules.THEMES), default='light')
    p.add_argument('--title', default=None, help='a title of at most %d characters' % rules.LIMITS['max_title'])
    p.add_argument('--format', choices=['pdb', 'mmcif'], default=None, help='the format; found from the first line when absent')
    p.add_argument('--svg', metavar='FILE', help='write the figure here')
    p.add_argument('--sidecar', metavar='FILE', help='write the report as JSON here')
    p.add_argument('--json', action='store_true', help='print the report as JSON')
    p.add_argument('--verify', metavar='FIGURE', help='check this figure against the structure; no figure is drawn')
    p.add_argument('--version', action='store_true')
    return p


def _metrics(items):
    out = []
    for t in items:
        name, eq, value = t.partition('=')
        if not eq:
            raise ValueError('a metric is NAME=VALUE: %s' % t[:30])
        out.append((name, value))
    return out


def _text(name, report, out):
    if report['verdict'] == 'refused' or report['verdict'] == 'differs':
        q = report['problems'][0]
        out.write('%s: %s, %s: %s\n' % (name, report['verdict'], q['code'], q['message']))
        for k, v in q.items():
            if k not in ('code', 'message'):
                out.write('  %s: %s\n' % (k, v))
        return
    if report['verdict'] == 'verified':
        out.write('%s: verified, the figure is what this tool draws from the structure; scene %s\n' % (name, report['scene_sha256']))
        return
    s, c = report['source'], report['counts']
    out.write('%s: drawn, scene %s\n' % (name, report['scene_sha256']))
    for m in report['measurements']:
        out.write('  %d  %s - %s  %.3f A (within %.3f A of the distance between the unrounded positions); B %s and %s; occupancy %s and %s\n' % (
            m['n'], m['a'], m['b'], m['distance'], m['rounding_bound'], m['b_factor_a'], m['b_factor_b'], m['occupancy_a'], m['occupancy_b']))
    out.write('  %s\n' % render.source_text({'source': s}).replace('\u00c5', 'A'))
    out.write('  drawn %d of %d atoms; left out by rule: %d hydrogen, %d alternate location; skipped %d\n' % (
        c['atoms_drawn'], c['atoms_in_model'], c['left_out']['hydrogen'], c['left_out']['alternate_location'], c['skipped']))
    for n in report['not_checked']:
        out.write('  not checked: %s: %s\n' % (n['item'], n['status']))


def _read(name, stdin, cap):
    if name == '-':
        return (stdin or sys.stdin.buffer).read(cap + 1)
    with open(name, 'rb') as f:
        return f.read(cap + 1)


def main(argv=None, stdout=None, stderr=None, stdin=None):
    out = stdout or sys.stdout
    err = stderr or sys.stderr
    try:
        args = _parser().parse_args(argv)
    except ValueError as e:
        err.write('%s\n' % e)
        return EXIT_USAGE
    except SystemExit as e:
        return 0 if e.code in (0, None) else EXIT_USAGE
    if args.version:
        out.write('%s %s\n' % (rules.TOOL, rules.VERSION))
        return EXIT_OK
    if not args.structure:
        err.write('give a structure file\n')
        return EXIT_USAGE
    try:
        metrics = _metrics(args.metric)
    except ValueError as e:
        err.write('%s\n' % e)
        return EXIT_USAGE
    from structure_check.rules import DEFAULT_LIMITS
    cap = DEFAULT_LIMITS['max_bytes']
    try:
        data = _read(args.structure, stdin, cap)
    except OSError:
        err.write('%s: the file cannot be read\n' % args.structure)
        return EXIT_USAGE
    if args.verify:
        try:
            with open(args.verify, 'rb') as f:
                svg = f.read(64 * 1024 * 1024 + 1)
        except OSError:
            err.write('%s: the file cannot be read\n' % args.verify)
            return EXIT_USAGE
        report = api.verify(svg, data, args.format)
        svg_out = None
    else:
        report, svg_out = api.make(data, args.format, measure=args.measure, show=args.show, plane=args.plane, axis=args.axis,
                                   model=args.model, altloc=args.altloc, source=args.source, confidence=args.confidence,
                                   metrics=metrics, theme=args.theme, title=args.title)
    if svg_out is not None and args.svg:
        try:
            with open(args.svg, 'wb') as f:
                f.write(svg_out)
        except OSError:
            err.write('%s: the file cannot be written\n' % args.svg)
            return EXIT_USAGE
    if args.sidecar:
        try:
            with open(args.sidecar, 'wb') as f:
                f.write(canonical(report) + b'\n')
        except OSError:
            err.write('%s: the file cannot be written\n' % args.sidecar)
            return EXIT_USAGE
    if args.json:
        out.write(json.dumps(report, sort_keys=True, indent=2, ensure_ascii=True) + '\n')
    else:
        _text(args.structure, report, out)
    return EXIT_OK if report['verdict'] in ('drawn', 'verified') else EXIT_REFUSED
