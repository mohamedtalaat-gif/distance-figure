"""
The structure files and the figures of the tests, described in code. VALID holds files that are drawn. HOSTILE holds files
and options that the tool must refuse, each with the code it must refuse with; a figure of the second kind is checked
against a structure with `verify`. scripts/make_fixtures.py writes the files, and a test checks that the stored files
are what these definitions make. Everything is made up by hand; no file here comes from a lab. MIT licence.
"""
import json

from . import synth

BASE = {'measure': [['C:601:HEM:FE', 'D:602:LIG:N1']], 'axis': ['C:601:HEM:NA', 'C:601:HEM:NC']}
HEME_PLANE = ['C:601:HEM:NA', 'C:601:HEM:NB', 'C:601:HEM:NC', 'C:601:HEM:ND']


def opts(**kw):
    out = json.loads(json.dumps(BASE))
    out.update(kw)
    return out


def mini_atoms():
    return synth.cysteine() + synth.heme() + synth.ligand()


def mini_cif(**kw):
    return synth.cif_text(mini_atoms(), **kw)


def mini_pdb(**kw):
    return synth.pdb_text(mini_atoms(), **kw)


def edit(text, old, new, count=1):
    assert old in text, old
    return text.replace(old, new, count)


def line_of(text, *parts):
    """The first line that holds all the parts."""
    for line in text.split('\n'):
        if all(p in line for p in parts):
            return line
    raise AssertionError(parts)


def with_line(text, parts, make):
    line = line_of(text, *parts)
    return text.replace(line, make(line), 1)


# ---------------------------------------------------------------- valid files

def _alternate():
    atoms = mini_atoms()
    out = []
    for a in atoms:
        if a.res == 'LIG' and a.name in ('C2', 'C3'):
            first = synth.Atom(a.group, a.name, a.element, a.res, a.chain, a.seq, a.xyz, alt='A', occ=0.6, b=a.b, label=a.label)
            second = synth.Atom(a.group, a.name, a.element, a.res, a.chain, a.seq, [a.xyz[0], a.xyz[1] + 0.4, a.xyz[2]], alt='B',
                                occ=0.4, b=a.b + 5.0, label=a.label)
            out += [first, second]
        else:
            out.append(a)
    return synth.cif_text(out)


def _hydrogens():
    atoms = mini_atoms()
    lig = [a for a in atoms if a.res == 'LIG']
    n1 = lig[0].xyz
    for k, off in enumerate([(0.9, 0.0, 0.3), (-0.9, 0.0, 0.3), (0.0, 0.9, 0.3)], 1):
        atoms.append(synth.Atom('HETATM', 'H%d' % k, 'H', 'LIG', 'D', 602, [round(n1[i] + off[i], 3) for i in range(3)], b=45.0))
    return synth.cif_text(atoms)


def _predicted():
    atoms = mini_atoms()
    for a in atoms:
        a.group = 'ATOM'
        a.label = a.seq
        a.b = 70.0 + (a.seq % 7)
    return synth.cif_text(atoms, resolution=None, method=None)


def _models():
    first = mini_atoms()
    second = synth.rotate(first, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], shift=(0.25, 0.0, 0.0))
    return synth.cif_text(first, models=[first, second])


def _insertion():
    atoms = mini_atoms()
    for a in atoms:
        if a.res == 'LIG':
            a.ins = 'A'
    return synth.cif_text(atoms)


def _nmr():
    first = mini_atoms()
    second = synth.rotate(first, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], shift=(0.0, 0.2, 0.0))
    return synth.pdb_text(first, resolution=None, method='SOLUTION NMR', models=[first, second])


def _coarse():
    return synth.cif_text(synth.rotate(mini_atoms(), [[1, 0, 0], [0, 1, 0], [0, 0, 1]], decimals=1), decimals=1)


def _ligand_negative():
    atoms = mini_atoms()
    for a in atoms:
        if a.res == 'LIG':
            a.seq = -3
            a.label = None
    return synth.cif_text(atoms)


VALID = {
    'pocket.cif': (lambda: synth.cif_text(synth.pocket()), 'the made-up complex in mmCIF'),
    'pocket.pdb': (lambda: synth.pdb_text(synth.pocket()), 'the same complex in PDB format'),
    'mini.cif': (mini_cif, 'a heme-like group, a ligand and a cysteine'),
    'alternate_location.cif': (_alternate, 'two atoms of the ligand with alternate locations A and B'),
    'hydrogens.cif': (_hydrogens, 'three hydrogen atoms on the ligand'),
    'predicted.cif': (_predicted, 'no experiment recorded; the B column holds a confidence'),
    'electron_microscopy.cif': (lambda: mini_cif(resolution=3.2, method="'ELECTRON MICROSCOPY'", em=True), 'a resolution from the reconstruction'),
    'theoretical.cif': (lambda: mini_cif(resolution=None, method="'THEORETICAL MODEL'"), 'a theoretical model'),
    'recorded_error.cif': (lambda: mini_cif(dpi='0.31'), 'a coordinate error recorded by the file'),
    'two_models.cif': (_models, 'two models of one structure'),
    'nmr.pdb': (_nmr, 'a solution NMR file with two models and no resolution'),
    'no_experiment.pdb': (lambda: mini_pdb(resolution=None, method=None), 'no method and no resolution'),
    'insertion_code.cif': (_insertion, 'the ligand has an insertion code'),
    'negative_number.cif': (_ligand_negative, 'the ligand has a negative residue number'),
    'coarse.cif': (_coarse, 'coordinates written with one decimal'),
}


# ------------------------------------------------------------- hostile files

def _cif_edits():
    c = mini_cif
    p = mini_pdb
    fe = ('HETATM', ' FE ')
    h = {}
    h['empty.cif'] = (lambda: '', 'structure-refused')
    h['blank_lines.cif'] = (lambda: '\n\n  \n', 'structure-refused')
    h['comment_only.cif'] = (lambda: '# nothing here\n', 'structure-refused')
    h['not_a_structure.cif'] = (lambda: 'hello world\n', 'structure-refused')
    h['binary_byte.cif'] = (lambda: c() + '\x00', 'structure-refused')
    h['non_ascii.cif'] = (lambda: edit(c(), 'data_MADE_UP', 'data_MADE_UP\n# caf\u00e9'), 'structure-refused')
    h['nan_coordinate.cif'] = (lambda: with_line(c(), fe, lambda l: edit(l, '0.000', 'nan')), 'structure-refused')
    h['inf_coordinate.cif'] = (lambda: with_line(c(), fe, lambda l: edit(l, '0.000', 'inf')), 'structure-refused')
    h['word_coordinate.cif'] = (lambda: with_line(c(), fe, lambda l: edit(l, '0.000', 'abc')), 'structure-refused')
    h['huge_coordinate.cif'] = (lambda: with_line(c(), fe, lambda l: edit(l, '0.000', '99999999.000')), 'structure-refused')
    h['missing_value.cif'] = (lambda: with_line(c(), fe, lambda l: l.rsplit(' ', 1)[0]), 'structure-refused')
    h['extra_value.cif'] = (lambda: with_line(c(), fe, lambda l: l + ' 7'), 'structure-refused')
    h['cut_short.cif'] = (lambda: c()[:-260], 'structure-refused')
    h['duplicate_atom.cif'] = (lambda: with_line(c(), fe, lambda l: l + '\n' + l), 'structure-refused')
    h['bad_occupancy.cif'] = (lambda: with_line(c(), fe, lambda l: edit(l, ' 1.00 ', ' 1.50 ')), 'structure-refused')
    h['bad_b_factor.cif'] = (lambda: with_line(c(), fe, lambda l: edit(l, ' 31.00 ', ' xx ')), 'structure-refused')
    h['unknown_element.cif'] = (lambda: with_line(c(), fe, lambda l: edit(l, 'HETATM 7 FE FE', 'HETATM 7 Qq FE')), 'structure-refused')
    h['mixed_line_endings.cif'] = (lambda: c().replace('\n', '\r\n', 1), 'structure-refused')
    h['bare_carriage_return.cif'] = (lambda: edit(c(), 'data_MADE_UP', 'data_MADE\rUP'), 'structure-refused')
    h['no_atom_site.cif'] = (lambda: "data_MADE_UP\n#\n_exptl.method   'X-RAY DIFFRACTION'\n#\n", 'structure-refused')
    h['no_z_column.cif'] = (lambda: edit(c(), '_atom_site.Cartn_z', '_atom_site.Cartn_w'), 'structure-refused')
    h['unterminated_quote.cif'] = (lambda: edit(c(), "'X-RAY DIFFRACTION'", "'X-RAY DIFFRACTION"), 'structure-refused')
    h['bad_model_number.cif'] = (lambda: with_line(c(), fe, lambda l: l[:-1] + 'x'), 'structure-refused')
    h['pdb_short_record.pdb'] = (lambda: with_line(p(), fe, lambda l: l[:53]), 'structure-refused')
    h['pdb_word_coordinate.pdb'] = (lambda: with_line(p(), fe, lambda l: l[:30] + '     abc' + l[38:]), 'structure-refused')
    h['pdb_nan.pdb'] = (lambda: with_line(p(), fe, lambda l: l[:30] + '     nan' + l[38:]), 'structure-refused')
    h['pdb_bad_serial.pdb'] = (lambda: with_line(p(), fe, lambda l: l[:6] + 'abcde' + l[11:]), 'structure-refused')
    h['pdb_duplicate_atom.pdb'] = (lambda: with_line(p(), fe, lambda l: l + '\n' + l), 'structure-refused')
    h['pdb_model_repeated.pdb'] = (lambda: edit(synth.pdb_text(None, models=[mini_atoms(), mini_atoms()]), 'MODEL        2', 'MODEL        1'),
                               'structure-refused')
    h['pdb_no_atoms.pdb'] = (lambda: 'HEADER    MADE UP\nEND\n', 'structure-refused')
    h['pdb_unclosed_model.pdb'] = (lambda: edit(synth.pdb_text(None, models=[mini_atoms()]), 'ENDMDL\n', ''), 'structure-refused')
    return h


def _big_residue():
    """One residue of 984 atoms 3 A apart, beside the heme-like group of 17: 1001 atoms, one more than a figure may draw."""
    big = [synth.Atom('HETATM', 'C%d' % i, 'C', 'BIG', 'D', 700, [3.0 * (i % 10) + 20.0, 3.0 * ((i // 10) % 10), 3.0 * (i // 100)])
           for i in range(1, 985)]
    return synth.cif_text(synth.heme() + big)


def _letter_and_none():
    """An atom of the ligand written twice, once without a letter and once with the letter A."""
    out = []
    for a in mini_atoms():
        out.append(a)
        if a.res == 'LIG' and a.name == 'C2':
            out.append(synth.Atom(a.group, a.name, a.element, a.res, a.chain, a.seq, [a.xyz[0], a.xyz[1] + 0.8, a.xyz[2]], alt='A',
                                  occ=0.5, b=a.b, label=a.label))
    return synth.cif_text(out)


def _tool_cases():
    c = mini_cif
    t = {}

    def add(name, code, text=None, **kw):
        t[name] = ((text or c), opts(**kw), code)

    sel = 'bad-selector'
    add('selector_no_atom.cif', sel, measure=[['C:601:HEM:FE', 'D:602:LIG']])
    add('selector_blank.cif', sel, measure=[['', 'D:602:LIG:N1']])
    add('selector_space.cif', sel, measure=[['C:601:HEM:F E', 'D:602:LIG:N1']])
    add('selector_word_number.cif', sel, measure=[['C:six:HEM:FE', 'D:602:LIG:N1']])
    add('selector_long_number.cif', sel, measure=[['C:123456789:HEM:FE', 'D:602:LIG:N1']])
    add('selector_extra_field.cif', sel, measure=[['C:601:HEM:FE:X', 'D:602:LIG:N1']])
    add('selector_symbol.cif', sel, measure=[['C:601:HEM:FE;', 'D:602:LIG:N1']])
    add('selector_non_ascii.cif', sel, measure=[['C:601:HEM:F\u00e9', 'D:602:LIG:N1']])
    add('selector_in_plane.cif', sel, plane=['C:601:HEM:NA', 'C:601:HEM:NB', 'bad'], axis=[])
    add('selector_in_axis.cif', sel, axis=['C:601:HEM:NA', 'x'])
    add('selector_in_show.cif', sel, show=['C:601'])
    nf = 'atom-not-found'
    add('atom_name_missing.cif', nf, measure=[['C:601:HEM:XX', 'D:602:LIG:N1']])
    add('chain_missing.cif', nf, measure=[['Z:601:HEM:FE', 'D:602:LIG:N1']])
    add('number_missing.cif', nf, measure=[['C:999:HEM:FE', 'D:602:LIG:N1']])
    add('residue_name_wrong.cif', nf, measure=[['C:601:LIG:FE', 'D:602:LIG:N1']])
    add('insertion_code_missing.cif', nf, measure=[['C:601A:HEM:FE', 'D:602:LIG:N1']])
    add('chain_in_lower_case.cif', nf, measure=[['c:601:HEM:FE', 'D:602:LIG:N1']])
    add('plane_atom_missing.cif', nf, axis=[], plane=HEME_PLANE[:3] + ['C:601:HEM:NZ'])
    add('axis_atom_missing.cif', nf, axis=['C:601:HEM:NA', 'C:601:HEM:NZ'])
    add('show_residue_missing.cif', 'residue-not-found', show=['Z:1:GLY'])
    add('same_atom.cif', 'same-atom', measure=[['C:601:HEM:FE', 'C:601:HEM:FE']])
    add('duplicate_measurement.cif', 'duplicate-measurement', measure=[['C:601:HEM:FE', 'D:602:LIG:N1'], ['C:601:HEM:FE', 'D:602:LIG:N1']])
    add('duplicate_measurement_reversed.cif', 'duplicate-measurement', measure=[['C:601:HEM:FE', 'D:602:LIG:N1'], ['D:602:LIG:N1', 'C:601:HEM:FE']])
    add('no_measurement.cif', 'no-measurement', measure=[])
    partners = ['NA', 'NB', 'NC', 'ND', 'C1A', 'C2A', 'C3A', 'C4A', 'C5A', 'C6A', 'C7A', 'C8A', 'CHA']
    add('too_many_measurements.cif', 'too-many', measure=[['C:601:HEM:FE', 'C:601:HEM:' + n] for n in partners])
    add('too_many_shown.cif', 'too-many', show=['C:601:HEM'] * 25)
    add('too_many_plane_atoms.cif', 'too-many', axis=[], plane=['C:601:HEM:NA'] * 9)
    add('too_many_metrics.cif', 'too-many', source='predicted', confidence='pLDDT', metrics=[['m%d' % i, '1'] for i in range(7)])
    add('model_missing.cif', 'model-not-found', model=2)
    add('altloc_present.cif', 'altloc-present', text=VALID['alternate_location.cif'][0])
    add('altloc_present_in_shown_residue.cif', 'altloc-present', text=VALID['alternate_location.cif'][0], altloc='refuse',
        show=['D:602:LIG'])
    add('unknown_element_drawn.cif', 'unknown-element', text=lambda: synth.cif_text(
        mini_atoms() + [synth.Atom('HETATM', 'PT', 'PT', 'LIG', 'D', 602, [4.0, 0.0, 4.0], b=40.0)]))
    add('ambiguous_residue.cif', 'atom-ambiguous', text=lambda: synth.cif_text(
        mini_atoms() + [synth.Atom('HETATM', 'ZN', 'ZN', 'HEM', 'C', 601, [9.0, 0.0, 0.0], b=30.0, label=5, auth='C')]))
    add('atom_with_and_without_letter.cif', 'atom-ambiguous', text=_letter_and_none, altloc='first')
    add('figure_of_1001_atoms.cif', 'too-many-atoms', text=_big_residue, measure=[['C:601:HEM:FE', 'C:601:HEM:NA']],
        axis=['C:601:HEM:NA', 'C:601:HEM:NC'], show=['D:700:BIG'])
    add('plane_two_atoms.cif', 'plane-bad', axis=[], plane=['C:601:HEM:NA', 'C:601:HEM:NC'])
    add('plane_collinear.cif', 'plane-bad', axis=[], plane=['C:601:HEM:NA', 'C:601:HEM:NC', 'C:601:HEM:FE'])
    add('plane_and_axis.cif', 'bad-option', plane=HEME_PLANE)
    add('axis_one_atom.cif', 'bad-option', axis=['C:601:HEM:NA'])
    vu = 'view-undetermined'
    add('view_symmetric.cif', vu, text=lambda: synth.cif_text(synth.heme() + synth.ligand((0.6, 0.0, 0.0))),
        measure=[['C:601:HEM:FE', 'C:601:HEM:NA']], axis=[])
    add('axis_atoms_coincide.cif', vu, axis=['C:601:HEM:NA', 'C:601:HEM:NA'])
    add('atoms_on_one_point.cif', 'structure-refused', text=lambda: synth.cif_text([
        synth.Atom('HETATM', 'FE', 'FE', 'HEM', 'C', 601, [1.0, 2.0, 3.0]), synth.Atom('HETATM', 'N1', 'N', 'LIG', 'D', 602, [1.0, 2.0, 3.0])]),
        axis=[])
    add('two_atoms_only.cif', vu, text=lambda: synth.cif_text([
        synth.Atom('HETATM', 'FE', 'FE', 'HEM', 'C', 601, [0.0, 0.0, 0.0]), synth.Atom('HETATM', 'N1', 'N', 'LIG', 'D', 602, [0.0, 0.0, 2.0])]),
        axis=[])
    add('source_conflict.cif', 'source-conflict', source='predicted', confidence='pLDDT')
    add('predicted_without_confidence.cif', 'bad-option', text=VALID['predicted.cif'][0], source='predicted')
    add('confidence_for_a_file.cif', 'bad-option', confidence='pLDDT')
    add('metric_without_number.cif', 'bad-option', text=VALID['predicted.cif'][0], source='predicted', confidence='pLDDT', metrics=[['pTM', 'high']])
    add('metric_bad_name.cif', 'bad-option', text=VALID['predicted.cif'][0], source='predicted', confidence='pLDDT', metrics=[['p TM', '0.8']])
    add('bad_model_number.cif', 'bad-option', model=0)
    add('bad_altloc_value.cif', 'bad-option', altloc='both')
    add('bad_source_value.cif', 'bad-option', source='both')
    add('bad_theme_value.cif', 'bad-option', theme='blue')
    add('bad_title_symbol.cif', 'bad-option', title='<b>x</b>')
    add('title_too_long.cif', 'bad-option', title='x' * 81)
    return t


HOSTILE = {}
for _name, (_make, _code) in _cif_edits().items():
    HOSTILE[_name] = {'make': _make, 'options': opts(), 'code': _code, 'mode': 'make'}
for _name, (_make, _options, _code) in _tool_cases().items():
    HOSTILE[_name] = {'make': _make, 'options': _options, 'code': _code, 'mode': 'make'}


# --------------------------------------------------------- figures that differ

def figure_of(text, **options):
    """The figure that the tool draws from the text, as text."""
    from distance_figure import make
    report, svg = make(text.encode('ascii'), **dict(opts(), **options))
    assert report['verdict'] == 'drawn', report['problems']
    return svg.decode('ascii')


def _tampered():
    import hashlib
    import re

    def pocket_svg():
        return figure_of(VALID['pocket.cif'][0]())

    def rehash(svg, edit_scene):
        """The figure with its scene edited by `edit_scene` and the declared hash made to agree with the edit."""
        m = re.search(r'<metadata id="distance-figure">(.*?)</metadata>', svg, re.S)
        inner = json.loads(m.group(1).replace('&quot;', '"').replace('&lt;', '<').replace('&gt;', '>').replace('&amp;', '&'))
        edit_scene(inner['scene'])
        digest = hashlib.sha256(json.dumps(inner['scene'], sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode('ascii')).hexdigest()
        text = json.dumps(inner, sort_keys=True, separators=(',', ':'), ensure_ascii=True).replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;').replace('"', '&quot;')
        svg = svg.replace(m.group(1), text)
        return re.sub(r'data-scene-sha256="[0-9a-f]{64}"', 'data-scene-sha256="%s"' % digest, svg)

    def move_atom(scene):
        scene['atoms'][0]['xyz'][0] += 10

    def other_measure(scene):
        scene['options']['measure'] = [['C:601:HEM:FE', 'D:602:LIG:C5']]

    def wrong_type(scene):
        scene['options']['measure'] = 5

    def extra_key(scene):
        scene['options']['colour'] = 'red'

    d = {}
    d['not_a_svg.svg'] = (lambda: 'hello world\n', 'refused', 'not-a-figure')
    d['no_metadata.svg'] = (lambda: re.sub(r'<metadata.*?</metadata>', '', pocket_svg(), flags=re.S), 'refused', 'not-a-figure')
    d['hash_declared_wrongly.svg'] = (lambda: re.sub(r'data-scene-sha256="([0-9a-f])', lambda m: 'data-scene-sha256="' + ('1' if m.group(1) == '0' else '0'), pocket_svg(), count=1),
                                      'differs', 'figure-differs')
    d['scene_edited.svg'] = (lambda: pocket_svg().replace('&quot;distance_milli&quot;:2184', '&quot;distance_milli&quot;:2185', 1), 'differs', 'figure-differs')
    d['scene_and_hash_edited.svg'] = (lambda: rehash(pocket_svg(), move_atom), 'differs', 'figure-differs')
    d['measurement_changed.svg'] = (lambda: rehash(pocket_svg(), other_measure), 'differs', 'figure-differs')
    d['label_text_edited.svg'] = (lambda: pocket_svg().replace('2.184 &#197;', '2.194 &#197;', 1), 'differs', 'figure-differs')
    d['input_hash_edited.svg'] = (lambda: re.sub(r'input_sha256&quot;:&quot;[0-9a-f]{6}', lambda m: m.group(0)[:-6] + '000000', pocket_svg(), count=1), 'differs', 'figure-differs')
    d['metadata_not_json.svg'] = (lambda: re.sub(r'(<metadata id="distance-figure">).*?(</metadata>)', r'\1not json\2', pocket_svg(), flags=re.S), 'refused', 'not-a-figure')
    d['non_ascii.svg'] = (lambda: pocket_svg() + '\u00e9', 'refused', 'not-a-figure')
    d['options_wrong_type.svg'] = (lambda: rehash(pocket_svg(), wrong_type), 'refused', 'not-a-figure')
    d['options_extra_key.svg'] = (lambda: rehash(pocket_svg(), extra_key), 'refused', 'not-a-figure')
    d['empty.svg'] = (lambda: '', 'refused', 'not-a-figure')
    return d


for _name, (_make, _verdict, _code) in _tampered().items():
    HOSTILE[_name] = {'make': _make, 'options': {}, 'code': _code, 'mode': 'verify', 'structure': 'valid/pocket.cif', 'verdict': _verdict}

HOSTILE['structure_moved.svg'] = {
    'make': lambda: figure_of(VALID['pocket.cif'][0]()), 'options': {}, 'code': 'figure-differs', 'mode': 'verify',
    'structure': 'hostile/moved_structure.cif', 'verdict': 'differs'}
HOSTILE['moved_structure.cif'] = {
    'make': lambda: with_line(VALID['pocket.cif'][0](), ('LIG', ' N1 '), lambda l: edit(l, '0.600', '0.610')), 'options': opts(), 'code': None,
    'mode': 'support'}
