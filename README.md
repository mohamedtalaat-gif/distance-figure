# distance-figure

A Python package and a command line that draw an SVG figure of the distances between named atoms of a PDB or mmCIF file, and print beside every distance the experiment method, the resolution, the B-factors and the occupancies of the two atoms, and a hash of the scene. The distance is computed here from the coordinates as written. The method, the resolution, the B-factors and the occupancies are read from the file as written and are labelled "not checked". A figure can be checked later against the file it was drawn from: `--verify` draws it again from that file with the options recorded in the figure and requires the same bytes. It runs offline and needs `structure-check`, which reads the file strictly. I wrote it so that a distance in a figure, a slide or a table can be traced to a file, to a rule, and to the resolution and the B-factors it rests on.

```bash
python -m pip install .     # in a clone of this repository, Python 3.10 or later
```

```bash
python -m distance_figure tests/data/9BV6.cif --measure B:601:HEM:FE C:602:A1ASU:N11 --axis B:601:HEM:NA B:601:HEM:NC --title "9BV6: iron to ligand nitrogen" --svg docs/9BV6_iron_nitrogen.svg
```

```
tests/data/9BV6.cif: drawn, scene 8c17cf393943f161d737856484d6dc0e1928d33704b3326cbab9b8a9efded3e7
  1  B:601:HEM:FE - C:602:A1ASU:N11  2.207 A (within 0.003 A of the distance between the unrounded positions); B 70.96 and 79.66; occupancy 1.0 and 1.0
  experimental: X-RAY DIFFRACTION; resolution 3.10 A
  drawn 68 of 3529 atoms; left out by rule: 0 hydrogen, 0 alternate location; skipped 0
  not checked: experimental method: read from the file as written, not checked
  not checked: resolution: read from the file as written, not checked
  not checked: B-factors: read from the file as written, not checked
  not checked: occupancies: read from the file as written, not checked
  not checked: coordinate error: not recorded in the file and not estimated here
```

![The distance between the iron of the heme and a nitrogen of the ligand in PDB entry 9BV6, with the method, the resolution, the B-factors and the scene hash under the figure](docs/9BV6_iron_nitrogen.svg)

The image is the file `docs/9BV6_iron_nitrogen.svg` that the command above writes. A test draws it again and compares the bytes. The first atom of `--axis` to the second is the line of sight, so the heme is seen edge-on and the measured line lies across the picture. The table under the figure prints, for each distance, the two atoms, the distance, the bound that the digits of the coordinates leave in it, the method and the resolution, the two B-factors and occupancies, and the first twelve characters of the scene hash. The whole hash, the version of the tool, the first twelve characters of the hash of the rules and of the input, and what was left out are under the table.

A figure is checked against its structure file. It is verified when this tool draws the same bytes from that file with the options that the figure records, and the exit status is 1 when it differs or is not a figure of this tool:

```bash
python -m distance_figure tests/data/9BV6.cif --verify docs/9BV6_iron_nitrogen.svg
```

```
tests/data/9BV6.cif: verified, the figure is what this tool draws from the structure; scene 8c17cf393943f161d737856484d6dc0e1928d33704b3326cbab9b8a9efded3e7
```

An atom that is not exactly one atom of the model is refused, with the names that are there, and the exit status is 1. Nothing is repaired or guessed:

```bash
python -m distance_figure tests/data/9BV6.cif --measure B:601:HEM:FE B:601:HEM:XX
```

```
tests/data/9BV6.cif: refused, atom-not-found: An atom that was named is not in the model.
  atom: B:601:HEM:XX
  option: measure
  residue: B:601:HEM
  atoms: 43
  names: ['C1A', 'C1B', 'C1C', 'C1D', 'C2A', 'C2B', 'C2C', 'C2D', 'C3A', 'C3B', 'C3C', 'C3D']
```

| Option | Meaning |
| --- | --- |
| `FILE` | a PDB or mmCIF file; `-` reads standard input |
| `--measure ATOM ATOM` | a distance between two atoms named `CHAIN:NUMBER:RESIDUE:ATOM`, repeatable up to 12 times; the first one sets the horizontal axis |
| `--show RESIDUE` | draw a residue that has no measured atom, named `CHAIN:NUMBER:RESIDUE`, repeatable |
| `--plane ATOM` | look along the normal of the plane of these atoms (3 to 8), repeatable |
| `--axis ATOM ATOM` | look along the line from the first atom to the second, from the side of the second |
| `--model N` | the model number (the first model of the file when absent) |
| `--altloc refuse`, `--altloc first` | refuse a residue of the figure that has alternate locations (default), or keep the atoms with no letter and those with the first letter of that residue |
| `--source file`, `--source predicted` | `file`: the experiment recorded in the file (default); `predicted`: a predicted structure, whose B column is a confidence |
| `--confidence NAME` | for a predicted structure, what the B column holds, such as `pLDDT` |
| `--metric NAME=VALUE` | for a predicted structure, a confidence of the run, printed as given and not checked, repeatable |
| `--theme light`, `--theme dark` | the palette (default `light`) |
| `--title TEXT` | a title of at most 80 characters |
| `--format pdb`, `--format mmcif` | read the input as that format; by default the first line decides |
| `--svg FILE` | write the figure here |
| `--sidecar FILE` | write the report as JSON here |
| `--json` | print the whole report as JSON |
| `--verify FIGURE` | check this figure against the structure; no figure is drawn |
| `--version` | print the version |

The exit status is 0 when a figure is drawn or verified, 1 when the input is refused or a figure differs, and 2 when the command is wrong.

## From Python

```python
import distance_figure

with open("complex.cif", "rb") as f:
    data = f.read()
report, svg = distance_figure.make(data, measure=[["B:601:HEM:FE", "C:602:A1ASU:N11"]], axis=["B:601:HEM:NA", "B:601:HEM:NC"])
report["verdict"]                    # "drawn" or "refused"; svg is None when refused
report["measurements"][0]["distance"]    # 2.207
distance_figure.verify(svg, data)["verdict"]   # "verified", "differs" or "refused"
```

`make_file(path, ...)` reads a file. A report is a plain dictionary and `canonical(report)` gives its bytes (sorted keys, no spaces, ASCII), the same on every machine.

## What the numbers are

**Distance.** The distance, in A (Angstrom), between the centres of two atoms of one model, from the coordinates as written in the file. It is computed from whole micro-Angstrom values with an exact integer square root and rounded half up to three decimals. No symmetry mate, no average over alternate locations and no hydrogen position is added. There is no probe and no radius set in the distance. The only radii in the tool are the covalent radii of the table below, which decide which two atoms of a residue are joined by a stick in the drawing, and no printed number depends on them.

**Naming an atom.** `CHAIN:NUMBER:RESIDUE:ATOM`, as in `B:601:HEM:FE`. The number may be negative and may carry an insertion code (`D:602A:LIG:N1`). In a PDB file these are the chain, the residue number, the insertion code, the residue name and the atom name of the columns. In an mmCIF file the chain is `label_asym_id`, the number is `auth_seq_id` (`label_seq_id` where the file writes it as unknown), and the residue and atom names are the `label` ones, each with the `auth` column used only when the `label` column is absent. A name that is not exactly one atom of the model is refused: no atom with that name, two atoms with it, or a residue name that two residues of the model share.

**Model.** The model number given with `--model`, or the first model of the file. A model that is not in the file is refused.

**Alternate locations.** With `--altloc refuse` (the default) a residue of the figure that has an alternate location is refused. With `--altloc first` the atoms with no letter and those with the first letter of that residue are kept, the others are left out and counted in the caption. No occupancy is averaged.

**Numerical uncertainty.** A distance carries the bound that the digits of the coordinates leave in it. The coordinates are written to a step, which is the largest power of ten of micro-Angstrom that divides every coordinate of the model and is at most 1 A (0.001 A for the usual three decimals). If the writer rounded to that step, each coordinate is within half a step of the value it was rounded from, so the distance of the written points is within the square root of 3 times the step of the distance between the unrounded points, and the printed number is rounded to the nearest 0.001 A, which adds 0.0005 A. The bound printed is the sum, rounded up to a thousandth: 0.003 A for three decimals. It is a statement about the written digits and not the uncertainty of the structure. On 20000 random pairs of points written to three decimals (seed 1) the largest difference between the printed distance and the distance before rounding was 0.00165 A.

**Coordinate uncertainty.** It is not estimated. A B-factor is not an uncertainty of a position, and the figure does not call it one. When an mmCIF file records the diffraction precision index (`_refine.pdbx_overall_SU_R_Blow_DPI`), it is printed as written and labelled as read from the file; otherwise the figure says that no coordinate error is recorded and none is estimated here.

**What is printed beside a distance, and where it comes from.**

| Printed | Read from | Checked here |
| --- | --- | --- |
| the distance and its bound | the coordinates | computed here; compared with gemmi on 1123 distances |
| the method | `_exptl.method`, or `EXPDTA` of a PDB file, in capitals | not checked |
| the resolution | `_refine.ls_d_res_high`, or `_em_3d_reconstruction.resolution`, or `REMARK   2 RESOLUTION.` of a PDB file; the smallest if there are several | not checked |
| the B-factors | the B column of the two atoms, to two decimals | not checked |
| the occupancies | the occupancy column of the two atoms, to two decimals | not checked |
| the coordinate error | `_refine.pdbx_overall_SU_R_Blow_DPI`, as written | not checked; never computed |

A resolution that is not a plain decimal (at most three digits before the point and four after it) is read as not stated, and the figure says so. With `--source predicted --confidence pLDDT` the B column is named as the confidence it holds, no resolution is printed, the metrics given with `--metric` are printed as given and not checked, and a file that records an experiment is refused with `source-conflict`.

**The scene and its hash.** The scene is the canonical description of what is drawn: the drawn atoms with their coordinates rounded to 0.001 A, the sticks, the measurements with the facts printed beside them, the view, the options, the palette, the canvas and the version of the renderer with the hash of the rules. Its SHA-256 is printed in full under the figure and in part beside each distance. It is the hash of the scene and not of the pixels. It changes with a drawn coordinate by a thousandth, a drawn atom, the B-factor or the occupancy of a measured atom, the method or the resolution of the file, the order of the two atoms of a measurement and the order of the measurements, the viewing axis, the theme, the title, an extra residue, and a changed constant of the rules. It does not change with an atom of the file that is not drawn, the B-factor of an atom that is drawn and not measured, a remark of the file, the order of the atoms in the file, or the format of the file (the same structure in PDB and in mmCIF gives one scene).

**The view.** Nothing is chosen by eye. The viewing axis is the normal of the plane of the atoms named with `--plane`, or the line named with `--axis`, or else the axis of least spread of the drawn atoms. The horizontal axis is the first measurement projected on the screen; when that projection is shorter than 0.5 A, because the measurement lies along the line of sight, it is the axis of most spread across the line of sight. With no `--axis`, the side from which the figure is seen is the one that puts the drawn atom farthest from the horizontal axis above it. The same file and options give the same view. A scene whose coordinates do not fix one view is refused with `view-undetermined`: the two axes of least spread differ by 1 percent or less of the largest spread, the two atoms of an axis are less than 0.5 A apart, or two atoms on opposite sides lie at one distance (within 0.01 A) from the axis that decides a side. Atoms of a plane that lie near a line (the root of the sum of the squared offsets across the line through them is under 0.1 A), or that are fewer than three, are refused as `plane-bad`. The projection is orthographic, and the figure is scaled to fit its box, at most 60 pixels to the A.

When a structure is turned and moved and written again to three decimals, the coordinates are rounded again and the view found from them moves a little. I measured the largest movement of any atom on the screen over 300 seeded rotations of a made-up complex (`scripts/measure_noise.py`): 1.453 pixels when the viewing axis is the axis of least spread, 0.627 when it is a plane, and 0.162 when it is an axis. A test repeats the first hundred seeds and requires that none goes beyond those numbers.

**What is drawn.** The atoms of the residues named in the options. A hydrogen (H or D) is left out unless it is named in a measurement, a plane or an axis, and is counted. A stick joins two atoms of one residue when their distance is at most the sum of their covalent radii plus 0.4 A and at least 0.5 A. A stick is a drawing aid: no bond is assigned and no interaction is named. The covalent radii, in A, are those of Cordero et al.: H 0.31, D 0.31, C 0.76, N 0.71, O 0.66, F 0.57, P 1.07, S 1.05, Cl 1.02, Br 1.20, I 1.39, Se 1.20, Fe 1.32, Zn 1.22, Mg 1.41, Ca 1.76, Mn 1.39, Cu 1.32, Co 1.26, Ni 1.24, Na 1.66, K 2.03. A drawn atom with another element is refused (`unknown-element`), and so is a figure of more than 1000 atoms.

## The problems

A refusal is a report with `verdict: refused`, one code of the closed list below, its sentence and the values found. Nineteen codes.

| Code | Meaning |
| --- | --- |
| `structure-refused` | The structure file is refused by the strict reader and is not drawn. |
| `bad-option` | An option has a value that is not allowed. |
| `no-measurement` | No measurement was asked for. |
| `too-many` | More measurements, residues, plane atoms or metrics were asked for than the limits allow. |
| `bad-selector` | An atom is not named as CHAIN:NUMBER:RESIDUE:ATOM. |
| `atom-not-found` | An atom that was named is not in the model. |
| `atom-ambiguous` | An atom that was named is more than one atom of the model, or two drawn atoms have the same name. |
| `same-atom` | A measurement joins an atom to itself. |
| `duplicate-measurement` | The same pair of atoms was asked for twice. |
| `residue-not-found` | A residue that was named is not in the model. |
| `model-not-found` | The model that was asked for is not in the file. |
| `altloc-present` | A residue of the figure has alternate locations and the rule is to refuse them. |
| `unknown-element` | A drawn atom has an element that the table of the tool does not hold. |
| `too-many-atoms` | The figure would draw more atoms than the limit allows. |
| `plane-bad` | The atoms named for the plane do not give a plane. |
| `view-undetermined` | The coordinates do not fix one view: two axes of equal spread, an axis that is not one, or two atoms on opposite sides at one height. |
| `source-conflict` | The source that was asked for does not agree with what the file records. |
| `not-a-figure` | The input is not a figure of this tool. |
| `figure-differs` | The figure is not what this tool draws from the file and its recorded options. |

The limits are 12 measurements, 24 residues that are shown without a measurement, 8 atoms for a plane, 6 metrics, 80 characters for a title and 1000 drawn atoms. The reader adds its own: 256 MiB for a file and 1000000 atoms. A larger input is refused and not cut. The tool does not skip anything: `skipped` in the report is always 0, and a file that the strict reader refuses is refused whole.

## The report

`verdict`, `scene_sha256`, `measurements` (for each: n, a, b, distance, rounding bound, the B-factors and occupancies of the two atoms, and the first twelve characters of the scene hash), `source` (kind, methods, resolution, dpi, the column the B values come from, metrics), `counts` (atoms in the model, atoms drawn, residues shown, what was left out and why, the rounding step in micro-Angstrom, and skipped), `view` (axis, horizontal, matrix, centre, scale), `checked`, `not_checked` and `not_done` (the list of what a run never does), `skipped`, `problems`, `scene` (everything that the hash covers) and `provenance`. Distances are in A, rounded to three decimals; B-factors and occupancies to two. The figure holds the scene and the provenance in a `metadata` element, which is what `--verify` reads.

## The record of a run

`provenance` holds the SHA-256 and the size of the input, the SHA-256 of the parameters, the SHA-256 of the rules of this tool, the version of the tool, and the version and the rules hash of `structure-check`. The rules are everything that decides what is drawn or printed apart from the input and the options (`distance_figure/rules.py`): the limits, the canvas, the palette, the table of covalent radii and element colours, the rule of the view, the texts of the definitions and the list of codes. A test pins their hash. There is no model. The report holds no date, no machine and no path on purpose, so the same input and options give the same bytes wherever they are run.

## Tests

`python scripts/check_test_count.py tests` runs every test file and counts the functions named `test` in them. The count has to equal the number the runner reports as run and as passed (423 of 423). The suite passes on Python 3.10, 3.12 and 3.13.

- `test_reference.py` and `tests/reference/gemmi.json`: 1123 distances between atoms in 10 files, with the B-factors, the occupancies, the method and the resolution, written by gemmi 0.7.5 for the same atoms (`scripts/make_reference_values.py`, seed 20261224, which shares no code with the package). The distances agree to 0.0005 A at most, the largest difference being 0.0004999547 A; the B-factors to 7.3e-06 and the occupancies to 2.4e-08.
- `test_distance.py`: closed forms, the exact rounding, the bound, every pair of a made-up complex against `math.dist`, and 20000 seeded random pairs against the bound.
- `test_geometry.py`: the axes of a spread by Jacobi rotations against closed forms, the plane, and the rule that fixes one view.
- `test_sources.py`, `test_edges.py`: the method, the resolution and the coordinate error as the file writes them, predicted structures, alternate locations, models, hydrogens, extra residues, insertion codes and negative numbers.
- `test_hash.py`, `test_render.py`: what changes the hash of the scene and what does not, and the figure as a file: well formed, plain, deterministic and made from the scene alone.
- `test_verify.py`: a figure is verified against its structure, and every kind of change to the figure or to the structure is found.
- `test_invariance.py`: a turn and a move of the structure change the hash and not the picture beyond the measured noise, and the order of the atoms, the thread count of the environment, the hash seed of Python, the folder and the locale change no byte.
- `test_hostile.py` and `tests/fixtures/hostile/`: 99 files. 98 are refused with their codes: 84 structure files with their options, tried through the library and through the command line where it can say the options, and 14 figures that `--verify` refuses or finds different. The last file is a changed structure that one figure is checked against. The files are written by `scripts/make_fixtures.py`.
- `test_options.py`, `test_pins.py`: every option and every limit at its exact boundary, and the constants and the places where a constant decides between two results, tried at the place itself (a stick at the longest and the shortest distance that the rule allows, a figure of exactly 1000 atoms and of 1001, a plane just thick enough, an axis just long enough).
- `test_fuzz.py`: 30 changed copies of each of 15 valid files, 400 random sets of options, 300 random changes of the bytes of a figure and a changed, a removed and an added byte at places spread over a whole figure, 40 random made-up structures and 30 random numbers of decimals, from a fixed seed. Each run is drawn or refused with a code of the list and none raises; each drawn run holds distances that a plain recomputation from the atoms of the reader gives again, and its figure is well formed and verified.
- `test_provenance.py`, `test_rules.py`: the keys of the report, the pinned values of the made-up fixtures, the pinned hash of the rules, the closed list of codes, and a scan of the text for long dashes, names of tools and local paths.
- `test_cli.py`: exit codes, the text, every option, standard input, the files written, and a file and an input that are over the cap, which are refused and not cut.
- `test_budget.py`: the budgets of the section below.
- `test_readme.py`: the tables, commands, numbers and counts of this file are the real ones.

To see whether the tests would notice a mistake, I changed the package in 160 ways by hand and ran the tests on each copy (`scripts/fault_exercise.py`). All 160 are caught. Three more changes that I tried leave every result as it was, and the script says why for each, so they are not counted.

`scripts/cross_check.py` compares the tool with gemmi on any folder of structure files, pair by pair. It is not part of the test run.

## Limits

- It does not check what the file says about its experiment. The method, the resolution, the B-factors, the occupancies and the precision index are printed as the file writes them, and a file whose header was changed gives a figure with the changed header. The figure says so under its table.
- **coordinate uncertainty**: it is not estimated. Only a value that the file records is printed, as recorded, and the bound of a distance is the one that the written digits leave in it.
- **bonds**: a stick is a drawing aid (two atoms of one residue closer than the sum of their covalent radii plus 0.4 A). No bond order, charge or interaction is assigned or named.
- **interactions**: no hydrogen bond, stacking or metal coordination is called. A distance is printed with the facts of the file and is not read.
- **hidden surfaces**: depth is drawn by painting from far to near. There is no shadow and no exact removal of hidden parts, so a crowded view can hide an atom behind another.
- **symmetry mates**: only the atoms of the file are present, so a contact with a neighbour in the crystal is not drawn or measured.
- **raster images**: the figure is an SVG file, and no PNG is made.
- **font metrics**: text is set in the font of the viewer and its width is not measured, so labels on a crowded figure can overlap. The table under the figure holds every value in full.
- Only the atoms of the residues that are named are drawn, and only atoms of one model. A residue is found by its name, so two residues of the model with one name are refused and not told apart.
- The view is orthographic. It has no perspective and no choice of a view by eye. A structure with no view that its coordinates fix is refused and not drawn from a view picked for it.
- Measured on one Mac with Python 3.13 (the tests allow several times these): the public entry of 3529 atoms with one distance takes 0.09 s and 6.5 MB, and its figure is 30627 bytes and its report 9695 bytes; a made-up structure of 12660 atoms (972000 bytes) with one distance takes 0.24 s and 21 MB; a residue of 983 atoms drawn whole with the heme (1000 atoms, the most that a figure holds) takes 0.15 s and 2.6 MB, and its figure is 213330 bytes and its report 66931 bytes; checking that figure takes 0.15 s. All 84 hostile structure files together are refused in 0.05 s with a peak of 1.5 MB. The budgets are tests: a figure within 10 s for each of these sizes, all the hostile files together within 30 s, a figure and a report of the public entry of at most 100 KiB each, a figure of the largest residue of less than 1 MiB, a refusal report of less than 4096 bytes, and a peak of memory below 200 MB for the large structure and 100 MB for the largest residue. There is no network use, so there is no payload over a link to measure.
- I compared the tool with gemmi on 165 mmCIF files that I had on disk, named by a four-character PDB code and holding the data block of that code, with 12 seeded random pairs of atoms in each (`scripts/cross_check.py`, seed 20261224). All 165 were read. 160 were compared, with 1920 distances, and the largest difference between a printed distance and gemmi's was 0.0005000 A, which is the rounding to three decimals; the other 5 were refused because a drawn residue holds an element that the table does not. The B-factors, the occupancies, the method and the resolution agree on all 160. These files are not in this repository and no test repeats this comparison.
- I ran the tests on a Mac. The CI runs them on Linux with Python 3.10, 3.12 and 3.13. I did not run them on Windows.

## Data and credits

The structure in the tests that is not made up is PDB entry 9BV6 (doi:10.2210/pdb9bv6/pdb), whose data are in the public domain under CC0 1.0, with the block that holds the contact author's e-mail address left out and nothing else changed. It is described in Wang, J., Nithianantham, S., Chai, S.C., Jung, Y.H., Yang, L., Ong, H.W., Li, Y., Zhang, Y., Miller, D.J. and Chen, T., "Decoding the selective chemical modulation of CYP3A4", Nat Commun 16, 3423 (2025), doi:10.1038/s41467-025-58749-8. Every other structure in the tests is made up (`tests/synth.py`). The reference values were computed with gemmi (MPL-2.0; Wojdyr, J Open Source Softw 7:4200, 2022), which the scripts run and the tests do not need. The covalent radii are those of Cordero, Gomez, Platero, Alvarez et al. (Dalton Trans 2008:2832-2838). The file is read with `structure-check`. I wrote the code for the checks of BrainPermit (Gabr Lab, Columbia University) and took no code from other tools.

## Licence

MIT, see `LICENSE`.
