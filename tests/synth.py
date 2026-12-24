"""
Made-up complexes for the tests. None of them is a real molecule or a real protein. The pocket is built by hand so that
the distances it must give are known: a heme-like group with an iron in the plane of four nitrogens, a ligand nitrogen at a
chosen offset above the iron, a cysteine sulfur below it, a few residues around, an additive, a water, and far away a
glycine and a sodium ion that touch nothing. MIT licence.
"""
import math
import random

# the four nitrogens of the plane
HEME_N = [('NA', (2.03, 0.0)), ('NB', (0.0, 2.03)), ('NC', (-2.03, 0.0)), ('ND', (0.0, -2.03))]


class Atom:
    def __init__(self, group, name, element, res, chain, seq, xyz, alt='', occ=1.0, b=20.0, ins='', auth=None, label=None):
        self.group, self.name, self.element, self.res, self.chain, self.seq = group, name, element, res, chain, seq
        self.xyz, self.alt, self.occ, self.b, self.ins = list(xyz), alt, occ, b, ins
        self.auth = auth or chain          # the auth_asym_id of an mmCIF row
        self.label = label                 # label_seq_id of an mmCIF row; None for a row that is not part of a chain


def _atom(group, name, element, res, chain, seq, x, y, z, b=20.0, **kw):
    if group == 'ATOM':
        kw.setdefault('label', seq)
    return Atom(group, name, element, res, chain, seq, (x, y, z), b=b, **kw)


def heme(iron_z=0.0, cofactor='HEM', chain='C', seq=601):
    """The heme-like group: FE, four N in the xy plane, eight alpha carbons 2.94 A from the origin, four meso carbons."""
    out = [_atom('HETATM', 'FE', 'FE', cofactor, chain, seq, 0.0, 0.0, iron_z, b=31.0)]
    for name, (x, y) in HEME_N:
        out.append(_atom('HETATM', name, 'N', cofactor, chain, seq, x, y, 0.0, b=28.0))
    alphas = [(2.75, 1.05), (2.75, -1.05), (-2.75, 1.05), (-2.75, -1.05), (1.05, 2.75), (-1.05, 2.75), (1.05, -2.75),
              (-1.05, -2.75)]
    for i, (x, y) in enumerate(alphas):
        out.append(_atom('HETATM', 'C%dA' % (i + 1), 'C', cofactor, chain, seq, x, y, 0.0, b=27.0))
    for i, (x, y) in enumerate([(2.45, 2.45), (-2.45, 2.45), (-2.45, -2.45), (2.45, -2.45)]):
        out.append(_atom('HETATM', 'CH%s' % 'ABCD'[i], 'C', cofactor, chain, seq, x, y, 0.0, b=26.0))
    return out


def ligand(n1=(0.6, 0.0, 2.1), comp='LIG', chain='D', seq=602):
    """A five-membered ring with one oxygen, placed with its nitrogen at `n1`; the rest follows rigidly."""
    rel = [('N1', 'N', (0.0, 0.0, 0.0)), ('C2', 'C', (1.1, 0.0, 0.8)), ('C3', 'C', (-1.0, 0.0, 0.85)),
           ('C4', 'C', (-0.7, 0.0, 2.2)), ('C5', 'C', (0.7, 0.0, 2.2)), ('O6', 'O', (-1.6, 0.0, 3.2))]
    return [_atom('HETATM', name, el, comp, chain, seq, round(n1[0] + p[0], 3), round(n1[1] + p[1], 3),
                  round(n1[2] + p[2], 3), b=40.0) for name, el, p in rel]


def cysteine():
    g = lambda name, el, x, y, z: _atom('ATOM', name, el, 'CYS', 'A', 1, x, y, z, b=24.0)
    return [g('N', 'N', -1.9, 0.5, -4.6), g('CA', 'C', -0.6, 0.6, -4.1), g('C', 'C', -0.2, 2.0, -4.4),
            g('O', 'O', -0.9, 2.9, -4.1), g('CB', 'C', 0.3, -0.1, -3.9), g('SG', 'S', 0.0, 0.0, -2.3)]


def pocket_residues():
    """Three residues around the ligand: an alanine, a ring of a phenylalanine above it and a serine."""
    a = lambda res, seq, name, el, x, y, z: _atom('ATOM', name, el, res, 'A', seq, x, y, z, b=22.0 + seq)
    ala = [a('ALA', 2, 'CA', 'C', 5.0, 0.4, 3.2), a('ALA', 2, 'CB', 'C', 4.6, 0.3, 3.5 + 1.3),
           a('ALA', 2, 'N', 'N', 6.3, 0.4, 3.0), a('ALA', 2, 'C', 'C', 4.3, -0.8, 2.6), a('ALA', 2, 'O', 'O', 4.4, -1.9, 3.0)]
    ring = [(1.4, 0.0), (0.7, 1.212), (-0.7, 1.212), (-1.4, 0.0), (-0.7, -1.212), (0.7, -1.212)]
    phe = [a('PHE', 3, name, 'C', x + 0.3, y, 7.8) for name, (x, y) in zip(('CG', 'CD1', 'CE1', 'CZ', 'CE2', 'CD2'), ring)]
    phe.append(a('PHE', 3, 'CB', 'C', 2.9, 0.0, 8.3))
    ser = [a('SER', 4, 'CA', 'C', -5.3, 0.5, 6.5), a('SER', 4, 'CB', 'C', -4.7, 0.3, 5.2),
           a('SER', 4, 'OG', 'O', -3.7, 0.1, 5.5), a('SER', 4, 'N', 'N', -6.6, 0.6, 6.4), a('SER', 4, 'C', 'C', -5.0, 1.7, 7.3)]
    return ala + phe + ser


def additive(comp='PG0', chain='E', seq=603):
    g = lambda name, el, x, y, z: _atom('HETATM', name, el, comp, chain, seq, x, y, z, b=55.0)
    return [g('O1', 'O', 0.0, 3.9, 3.4), g('C2', 'C', 0.0, 5.0, 4.2), g('C3', 'C', 0.0, 6.3, 3.5)]


def water(xyz=(3.0, -2.6, 4.1), seq=701):
    return [_atom('HETATM', 'O', 'O', 'HOH', 'F', seq, *xyz, b=44.0)]


def far_glycine():
    return [_atom('ATOM', 'CA', 'C', 'GLY', 'A', 5, 20.0, 0.0, 0.0, b=18.0)]


def far_ion(element='NA', xyz=(25.0, 0.0, 0.0), seq=801):
    return [_atom('HETATM', element, element, element, 'G', seq, *xyz, b=33.0)]


def pocket(n1=(0.6, 0.0, 2.1), iron_z=0.0, with_heme=True, with_cys=True, with_additive=True, with_water=True,
           ion=True, cofactor='HEM', ligand_comp='LIG'):
    """The whole made-up complex, the atoms in chain order."""
    atoms = cysteine() if with_cys else []
    atoms += pocket_residues() + far_glycine()
    if with_heme:
        atoms += heme(iron_z, cofactor)
    atoms += ligand(n1, ligand_comp)
    if with_additive:
        atoms += additive()
    if with_water:
        atoms += water()
    if ion:
        atoms += far_ion()
    return atoms


def rotate(atoms, matrix, shift=(0.0, 0.0, 0.0), decimals=3):
    """The atoms rotated by a 3x3 matrix and then moved by `shift`, rounded to the decimals of a file."""
    out = []
    for a in atoms:
        p = [round(sum(matrix[i][k] * a.xyz[k] for k in range(3)) + shift[i], decimals) for i in range(3)]
        out.append(Atom(a.group, a.name, a.element, a.res, a.chain, a.seq, p, a.alt, a.occ, a.b, a.ins, a.auth, a.label))
    return out


def rotation(seed):
    """A random rotation matrix from a seed."""
    rng = random.Random(seed)
    q = [rng.gauss(0, 1) for _ in range(4)]
    n = math.sqrt(sum(v * v for v in q))
    w, x, y, z = (v / n for v in q)
    return [[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]


def big(seed=7, residues=2000, spread=40.0, ligand_copies=4):
    """A large made-up structure for the time budget: random residues around a few copies of the pocket."""
    rng = random.Random(seed)
    atoms = []
    cells = {}

    def free(p):
        key = tuple(int(math.floor(v / 2.0)) for v in p)
        for i in (-1, 0, 1):
            for j in (-1, 0, 1):
                for k in (-1, 0, 1):
                    for q in cells.get((key[0] + i, key[1] + j, key[2] + k), ()):
                        if sum((p[t] - q[t]) ** 2 for t in range(3)) < 2.0 ** 2:
                            return False
        cells.setdefault(key, []).append(p)
        return True

    for c in range(ligand_copies):
        offset = (c * 30.0 - 45.0, 0.0, 0.0)
        for a in heme(chain='H', seq=900 + c) + ligand(comp='LIG', chain='L', seq=950 + c):
            a.xyz = [round(a.xyz[i] + offset[i], 3) for i in range(3)]
            free(a.xyz)
            atoms.append(a)
    for r in range(residues):
        centre = [rng.uniform(-spread, spread) for _ in range(3)]
        done = 0
        for t in range(60):
            if done == 7:
                break
            p = [round(centre[i] + rng.uniform(-2.2, 2.2), 3) for i in range(3)]
            if free(p):
                atoms.append(_atom('ATOM', ('N', 'CA', 'C', 'O', 'CB', 'CG', 'CD')[done], 'C', 'LEU', 'A', r + 1, *p, b=30.0))
                done += 1
    return atoms


def _name_field(a):
    n = a.name
    return n.ljust(4) if (len(n) == 4 or len(a.element) == 2) else (' ' + n).ljust(4)


def pdb_text(atoms, resolution=2.5, method='X-RAY DIFFRACTION', models=None):
    """A PDB file. `models` is a list of atom lists written as MODEL records; `atoms` is used when it is None."""
    lines = ['HEADER    MADE UP FOR THE TESTS']
    if method is not None:
        lines += ['EXPDTA    %s' % method]
    if resolution is not None:
        lines += ['REMARK   2', 'REMARK   2 RESOLUTION.    %.2f ANGSTROMS.' % resolution]
    serial = 0
    for number, group in enumerate(models or [atoms], 1):
        if models:
            lines.append('MODEL     %4d' % number)
        for a in group:
            serial += 1
            lines.append('%-6s%5d %s%1s%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s  ' % (
                a.group, serial, _name_field(a), a.alt, a.res, a.chain, a.seq, a.ins, a.xyz[0], a.xyz[1], a.xyz[2], a.occ,
                a.b, a.element))
        if models:
            lines.append('ENDMDL')
    lines.append('END')
    return '\n'.join(lines) + '\n'


def cif_text(atoms, resolution=2.5, block='MADE_UP', dpi=None, method="'X-RAY DIFFRACTION'", models=None, decimals=3,
             em=False):
    """An mmCIF file. `models` is a list of atom lists written with their model numbers; `atoms` when it is None."""
    cols = ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id',
            'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy', 'B_iso_or_equiv',
            'auth_seq_id', 'auth_comp_id', 'auth_asym_id', 'auth_atom_id', 'pdbx_PDB_model_num']
    lines = ['data_%s' % block, '#']
    if method is not None:
        lines += ['_exptl.method   %s' % method, '#']
    if resolution is not None and not em:
        lines += ['_refine.ls_d_res_high   %.2f' % resolution]
        if dpi is not None:
            lines += ['_refine.pdbx_overall_SU_R_Blow_DPI   %s' % dpi]
        lines += ['#']
    if resolution is not None and em:
        lines += ['_em_3d_reconstruction.resolution   %.2f' % resolution, '#']
    lines += ['loop_'] + ['_atom_site.%s' % c for c in cols]
    fmt = '%s %d %s %s %s %s %s %s %s %.{d}f %.{d}f %.{d}f %.2f %.2f %d %s %s %s %d'.format(d=decimals)
    serial = 0
    for number, group in enumerate(models or [atoms], 1):
        for a in group:
            serial += 1
            lines.append(fmt % (
                a.group, serial, a.element, a.name, a.alt or '.', a.res, a.chain, a.label if a.label is not None else '.',
                a.ins or '?', a.xyz[0], a.xyz[1], a.xyz[2], a.occ, a.b, a.seq, a.res, a.auth, a.name, number))
    lines.append('#')
    return '\n'.join(lines) + '\n'


def pocket_bytes(fmt='cif', **kwargs):
    atoms = pocket(**kwargs)
    return (cif_text(atoms) if fmt == 'cif' else pdb_text(atoms)).encode('ascii')
