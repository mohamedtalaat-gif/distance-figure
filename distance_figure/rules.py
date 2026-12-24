"""
The fixed values of distance-figure: the version, the defaults, the limits, the palette, the element table and the closed
list of refusal codes. Everything here that decides what is drawn or printed is part of the hash of the rules that every
sidecar and every figure carries. MIT licence.
"""

VERSION = '1.0.0'

TOOL = 'distance-figure'

# What the numbers of this tool are. It is written into every sidecar next to them.
QUANTITY = {
    'distance': {
        'unit': 'A',
        'definition': (
            'The distance between the centres of two atoms of one model, from the coordinates as written in the file. It is '
            'computed from whole micro-Angstrom values with an exact integer square root and rounded half up to three '
            'decimals. No symmetry mate, no average over alternate locations and no hydrogen position is added.'),
    },
    'rounding_bound': {
        'unit': 'A',
        'definition': (
            'The coordinates are written to a step, taken as the largest power of ten of micro-Angstrom that divides every '
            'coordinate of the model (at most 1 A). If the writer rounded to that step, each coordinate is within half a step '
            'of the value it was rounded from, so the distance of the written points is within sqrt(3) times the step of the '
            'distance between the unrounded points; the printed number is rounded to the nearest 0.001 A, which adds 0.0005 A. '
            'The bound is the sum, rounded up to a thousandth. It is a statement about the written digits and not the '
            'uncertainty of the structure.'),
    },
    'view': {
        'unit': 'none',
        'definition': (
            'The way the figure is turned is a rule of the coordinates and of the measurements: the view axis is the normal of '
            'the plane of the atoms named with plane, or the axis of least spread of the drawn atoms; the horizontal axis is '
            'the first measurement projected on the screen, or the axis of most spread; the sign of the vertical axis is the '
            'one that puts the drawn atom farthest from the horizontal axis above it. The same file and options give the same '
            'view. Nothing is chosen by eye.'),
    },
    'scene_hash': {
        'unit': 'none',
        'definition': (
            'SHA-256 of the canonical description of the scene: the drawn atoms with their coordinates rounded to 0.001 A, '
            'the sticks, the measurements with the facts printed beside them, the view matrix, the palette, the canvas and the '
            'renderer. It is a hash of the scene and not of the pixels.'),
    },
}

DEFAULTS = {
    'model': None,
    'altloc': 'refuse',
    'show': [],
    'plane': [],
    'axis': [],
    'source': 'file',
    'confidence': None,
    'metrics': [],
    'theme': 'light',
    'title': None,
}

ALTLOCS = ('refuse', 'first')
SOURCES = ('file', 'predicted')
THEMES = ('light', 'dark')

# Limits of what one run accepts. A larger request is refused and not cut.
LIMITS = {
    'max_measures': 12,
    'max_show': 24,
    'max_plane_atoms': 8,
    'max_metrics': 6,
    'max_title': 80,
    'max_drawn_atoms': 1000,
}

# The figure. Lengths are in pixels of the viewbox, text sizes in pixels, `wrap` in characters.
CANVAS = {
    'width': 760,
    'figure_height': 440,
    'margin': 46,
    'title_height': 30,
    'row_gap': 9,
    'line_height': 14,
    'wrap': 100,
    'font_size': 11,
    'label_size': 10,
    'max_scale': 60.0,
    'radius_factor': 0.35,
    'min_radius': 1.5,
    'stick_width': 3.0,
    'measure_width': 2.0,
    'label_offset': 14.0,
}

# The rule of the view (see QUANTITY['view']). Lengths in Angstrom. `eigen_gap` is a share of the largest spread: two axes
# whose spreads differ by less are not told apart. `tie` is the largest difference of two heights that is still a tie.
VIEW = {
    'min_axis': 0.5,
    'eigen_gap': 0.01,
    'tie': 0.01,
    'plane_spread': 0.1,
    'matrix_decimals': 9,
}

# Two atoms of one residue are joined by a stick when they are closer than the sum of their covalent radii plus this, and
# not closer than the minimum. It is a drawing aid and not a bond assignment.
STICK = {'tolerance': 0.4, 'minimum': 0.5}

# Coordinates in the figure are written with this many decimals.
SVG_DECIMALS = 2

# Measured by scripts/measure_noise.py: the largest movement on the screen, in pixels, of any atom of the made-up complex when
# it is turned by one of 300 random rotations and moved, and written again with three decimals, for each way of choosing the
# viewing axis. A test takes twice this number as its tolerance.
NOISE = {'seeds': 300, 'view_px': {'least_spread': 1.453, 'plane': 0.627, 'axis': 0.162}}

# The element table: covalent radius in Angstrom (Cordero et al., Dalton Trans 2008:2832-2838; the low spin value for iron,
# manganese and cobalt) and the colour of the atom in the light and in the dark palette. An element that is not here is
# refused and no radius or colour is chosen for it.
ELEMENTS = {
    'H': (0.31, '#cfd8dc', '#eceff1'),
    'D': (0.31, '#cfd8dc', '#eceff1'),
    'C': (0.76, '#6d7a82', '#aab4ba'),
    'N': (0.71, '#2f6fdb', '#6ea0ff'),
    'O': (0.66, '#d64541', '#ff7a73'),
    'F': (0.57, '#3aa655', '#6fd08a'),
    'P': (1.07, '#e08a1e', '#ffb454'),
    'S': (1.05, '#d9b81c', '#f2d44c'),
    'CL': (1.02, '#2ca25f', '#66c995'),
    'BR': (1.20, '#a2452b', '#d17a60'),
    'I': (1.39, '#6a3d9a', '#a37bd0'),
    'SE': (1.20, '#c2693a', '#e69a6e'),
    'FE': (1.32, '#c0561d', '#f08a52'),
    'ZN': (1.22, '#7a8fa6', '#a9bccf'),
    'MG': (1.41, '#4c9a4c', '#86c486'),
    'CA': (1.76, '#5aa0a8', '#8fcfd6'),
    'MN': (1.39, '#9b59b6', '#c08ad6'),
    'CU': (1.32, '#b87333', '#e0a06a'),
    'CO': (1.26, '#e05a8a', '#f08fb0'),
    'NI': (1.24, '#5b8c5a', '#8fbf8e'),
    'NA': (1.66, '#8a6fd6', '#b6a0f0'),
    'K': (2.03, '#a56fd6', '#c9a0f0'),
}
HYDROGEN = ('H', 'D')

# The palettes: background, text, secondary text, the measurement line, the sticks and the outline of an atom.
PALETTE = {
    'light': {'background': '#ffffff', 'text': '#1a1a1a', 'muted': '#4d4d4d', 'measure': '#c2185b', 'stick': '#8a949b',
              'outline': '#ffffff'},
    'dark': {'background': '#14171a', 'text': '#e8eaed', 'muted': '#a8aeb5', 'measure': '#ff6fa3', 'stick': '#7d878f',
             'outline': '#14171a'},
}

FONT = 'Helvetica, Arial, sans-serif'
MONO = 'Menlo, Consolas, monospace'

# Closed list of refusal codes. A sidecar holds the code, this sentence and the values found, nothing else.
CODES = {
    'structure-refused': 'The structure file is refused by the strict reader and is not drawn.',
    'bad-option': 'An option has a value that is not allowed.',
    'no-measurement': 'No measurement was asked for.',
    'too-many': 'More measurements, residues, plane atoms or metrics were asked for than the limits allow.',
    'bad-selector': 'An atom is not named as CHAIN:NUMBER:RESIDUE:ATOM.',
    'atom-not-found': 'An atom that was named is not in the model.',
    'atom-ambiguous': 'An atom that was named is more than one atom of the model, or two drawn atoms have the same name.',
    'same-atom': 'A measurement joins an atom to itself.',
    'duplicate-measurement': 'The same pair of atoms was asked for twice.',
    'residue-not-found': 'A residue that was named is not in the model.',
    'model-not-found': 'The model that was asked for is not in the file.',
    'altloc-present': 'A residue of the figure has alternate locations and the rule is to refuse them.',
    'unknown-element': 'A drawn atom has an element that the table of the tool does not hold.',
    'too-many-atoms': 'The figure would draw more atoms than the limit allows.',
    'plane-bad': 'The atoms named for the plane do not give a plane.',
    'view-undetermined': 'The coordinates do not fix one view: two axes of equal spread, an axis that is not one, or two atoms on opposite sides at one height.',
    'source-conflict': 'The source that was asked for does not agree with what the file records.',
    'not-a-figure': 'The input is not a figure of this tool.',
    'figure-differs': 'The figure is not what this tool draws from the file and its recorded options.',
}

# What a run never does. It is written into every sidecar.
NOT_DONE = [
    {'id': 'coordinate uncertainty', 'reason': 'the uncertainty of the coordinates of the structure is not estimated; only a value that the file records is printed, as recorded'},
    {'id': 'bonds', 'reason': 'a stick is a drawing aid (two atoms of one residue closer than the sum of their covalent radii plus 0.4 A); no bond order, charge or interaction is assigned or named'},
    {'id': 'interactions', 'reason': 'no hydrogen bond, stacking or metal coordination is called; a distance is printed with the facts of the file and not read'},
    {'id': 'hidden surfaces', 'reason': 'depth is drawn by painting from far to near; there is no shadow and no exact removal of hidden parts'},
    {'id': 'symmetry mates', 'reason': 'only the atoms of the file are present'},
    {'id': 'raster images', 'reason': 'the figure is an SVG file; no PNG is made'},
    {'id': 'font metrics', 'reason': 'text is set in the viewer font and its width is not measured, so labels on a crowded figure can overlap; the table under the figure holds every value in full'},
]
