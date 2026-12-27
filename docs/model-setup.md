# Building the cluster model

`pdb2reaction` computes on a cluster model: the residues around the substrate, cut out of the protein, with each cut bond capped by a hydrogen (a cap hydrogen).

## Quick guide

| Goal | What to do | Section |
| --- | --- | --- |
| Build the default model | Give the substrate, cofactors, and metals to `-c` | [Build the default model](#build-the-default-model) |
| See the atom count and charge before a long run | Run `extract` on its own, or `all --dry-run` | [Check the model](#check-the-model) |
| Make the calculation lighter | Lower `--max-atoms`, pick residues with `-r 0 --selected-resn`, or trim the model in PyMOL | [Make the model smaller](#make-the-model-smaller) |
| A residue involved in the reaction is missing, or only a fragment of it is included | Add the residue to `-c` or `--selected-resn`, or raise `--max-atoms` | [Make the model larger](#make-the-model-larger) |
| Use a model you built yourself | Omit `-c`, and freeze the boundary atoms with `--freeze-atoms` | [Use a model you built yourself](#use-a-model-you-built-yourself) |
| Decide or check the boundary by hand | Follow the checklist | [Building or auditing a cluster model manually](#building-or-auditing-a-cluster-model-manually) |
| Follow a reaction path on the whole enzyme | `path-opt` or `path-search` (up to the MEP) | [Compute the whole enzyme without extraction](#compute-the-whole-enzyme-without-extraction) |
| Freeze atoms or restrain a distance | `--freeze-links` (on by default), `--freeze-atoms`, `--distance-restraint` | [Freeze atoms and restrain distances](#freeze-atoms-and-restrain-distances) |

## Build the default model

Give the substrate to `-c`, and put the cofactors and metals in the same list. Each residue in the list is a center, and the residues around every center are chosen.

```bash
pdb2reaction extract -i 1.R.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' -o model.pdb --out-json
```

This is the bundled example in [`examples/`](https://github.com/t-0hmura/pdb2reaction/tree/main/examples). The model is written to `model.pdb`, and `result.json` next to it records the atom count without the cap hydrogens (`n_atoms_extracted`), the number of cap hydrogens (`n_link_hydrogens`), and the charge (`total_charge`). The model has `n_atoms_extracted + n_link_hydrogens` atoms.

The default model is built as follows:

- **Selection**: residues with a heavy atom within 3.5 Å of a center and waters bound to a center join first, then their salt-bridge, metal, and hydrogen-bond partners. The full rules are in [How residues are chosen](extract.md#how-residues-are-chosen).
- **Size**: the model has at most 500 atoms, cap hydrogens included (`--max-atoms`). Above that, residues and waters are removed in a fixed order, listed on the console; the residues that touch a center and can carry a charge go last.
- **Cuts**: an amino acid keeps its side chain from CB on. Its main chain is kept only where it touches a center or binds to a chosen residue, as peptide units that end at CA. Amino acids in `-c` keep their main chain as well.
- **Cap hydrogens**: each cut bond from a retained carbon to a removed heavy atom gets a hydrogen 1.09 Å from the carbon (atom `HL` in residue `LKH`).
- **Several structures**: give the reactant and product in one run, and the union of the residues selected in each structure is used for all of them, so every model has the same boundary. The inputs must list the same atoms in the same order. `--max-atoms` applies to the union. In the bundled example, `1.R.pdb` alone gives 498 atoms and `1.R.pdb` with `3.P.pdb` gives 490 atoms, both with charge 0.

## Check the model

Check the atom count and the charge before a long run. Run `extract` on its own as above, or add `--dry-run` to `all`:

```bash
pdb2reaction all -i 1.R.pdb 3.P.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' --dry-run
```

With `-c`, `--dry-run` extracts the model in a temporary directory and checks the charge and whether the electron count is even or odd; it runs no calculation and leaves no files. Read these lines on the console:

- **Atom count**: `Atoms after truncation: N` (one input) or `[extract:multi] Atoms after truncation (model k): N` (several inputs) counts the atoms before the cap hydrogens. Add the number of cap hydrogens from `[extract] Link-H to add: M` (one input) or `[extract:multi] link-H targets common across models: M` (several inputs). For `1.R.pdb` with `3.P.pdb` above, N + M = 490.
- **Charge**: `Total active site model charge`. With `--dry-run`, `[all] --dry-run extract: model total_charge = …` also appears.
- **Warnings**: `extract` warns when a bond is cut where no cap hydrogen goes (`all` stops instead), and when a residue looks like an amino acid but has an {ref}`unknown name <extract-modified-residue>`. Look at the boundary, the caps, and the charge.

After a real `all` run with `-c`, the model is kept as `_work/models/model_<input name>.pdb` in the output directory. Open it in a viewer and check that the residues involved in the reaction are in the model.

## Make the model smaller

DFT optimization is practical up to roughly 300 atoms. For `1.R.pdb` alone with the `-c` and `-l` above, the options below give these models; the atom counts include the cap hydrogens.

| How to build the model | Options | Atoms | Charge |
| --- | --- | --- | --- |
| Default extraction | — | 498 | 0 |
| Lower the atom limit | `--max-atoms 300` | 289 | +1 |
| Select by radius, without main-chain atoms | `--exclude-backbone` | 397 | +1 |
| …and waters | `--exclude-backbone --no-include-h2o` | 367 | +1 |
| Pick residues yourself | `-r 0 --selected-resn '44,63,186'` | 129 | −1 |
| Edit by hand | Open an extracted PDB in PyMOL, delete what you do not need, and save | — | — |

- **`--max-atoms`** removes residues and waters from the default model until it fits, in the order given in {ref}`Selection by rule <extract-selection-rule>`.
- **`--exclude-backbone`** selects by radius (`-r`, default 2.6 Å) and removes the main-chain atoms (N, CA, C, O, and their hydrogens) from amino acids, so each side chain is cut at CB; prolines keep their ring, and the main chain between peptide-bonded amino acids in `-c` stays. Side-chain contacts and contacts at retained proline ring atoms or their hydrogens can select a residue.
- **`--no-include-h2o`** leaves out the waters. With the default selection, residues that the atom limit had removed can take their place.
- **`-r 0 --selected-resn`** adds no residues by distance: the model holds the `-c` residues and the residues you list. In the bundled example, residues 44, 63, and 186 are the three closest to the methyl carbon of SAM (CS1); for your own system, pick the residues that take part in the reaction.
- **By hand**: delete residues in PyMOL or another viewer, save the file, and use it as in [Use a model you built yourself](#use-a-model-you-built-yourself).

`all` takes the same options, so the MLIP search can run on the small model from the start; see example 1 of [Validate the MLIP TS structure with DFT](dft-backend.md#examples). Removing residues changes the charge, so check the log each time.

## Make the model larger

Make the model larger when a residue involved in the reaction is missing, or when only a fragment of it is in the model.

- **Add the residue to `-c`** to keep it whole and to choose the residues around it too. With the radius selection, it stays whole only when `-r` is above 0 and `--exclude-backbone` is off.
- **Add the residue to `--selected-resn`** to add it without the residues around it. It keeps only its side chain unless its main chain is chosen as well. `--max-atoms` never removes the residues in `-c` and `--selected-resn`.
- **Raise `--max-atoms`** (default 500) to bring back the residues that the limit removed; the console lists them.
- **`--min-atoms`** adds residues beyond the rules, up to `--max-atoms`: hydrogen-bond partners of the model first, then the residues nearest to the centers.
- **Select by radius** with `-r`, for example `-r 4.0`: every residue with an atom within that distance joins, without a limit on the number of atoms.
- **`--radius-het2het`** (default 0, off) also selects by radius and adds a second cutoff measured only between atoms other than C, H, and D, on both the center side and the neighbor side. It picks up close N and O partners without enlarging the whole radius.
- **Residues of a partner chain** that the selection misses: add them to `-c` with their chain, such as `-c 'A:SAM,A:GPP,A:MG,B:MET:38'`.

For `1.R.pdb` of the bundled example, `--max-atoms 700` gives 648 atoms with charge 0, `-r 2.6` 632 atoms with charge +1, and `-r 4.0` 859 atoms with charge −1. A larger model costs more, and accuracy does not always improve with size. For your system, check that the barrier does not change when the model grows. To include the whole protein as the environment, use the ML/MM toolkit [mlmm-toolkit](https://github.com/t-0hmura/mlmm_toolkit).

## Use a model you built yourself

Omit `-c`, and `all` skips the extraction and uses the input as it is. Give the total charge with `-q`, or the charge of each residue name with `-l` (PDB/mmCIF input only).

```bash
pdb2reaction all -i cluster_R.pdb cluster_P.pdb -l 'LIG:+1' --tsopt --thermo
```

When you trim an extracted PDB, the cap hydrogens you keep still freeze their parents. Delete the cap hydrogens of the residues you removed; a cap hydrogen without its parent stops the run with `isolated LKH/HL`. Cap each new cut as in the checklist below. A model built without `extract` has no `LKH`/`HL` cap hydrogens unless you add them, so `--freeze-links` freezes nothing; freeze its boundary atoms with `--freeze-atoms`.

### Building or auditing a cluster model manually

Use this list when you decide the boundary yourself, or when you check a model that `extract` built.

- Choose the bonds to cut by their chemistry, not only by distance.
- Where you keep a main-chain fragment, stop both ends at CA and fill the valence with cap hydrogens.
- Cut side chains, ligands, and cofactors at nonpolar C–C single bonds where possible (usually CA–CB). Do not cut peptide C–N bonds, polar C–O or C–N bonds, aromatic or conjugated bonds, S–S bonds, or bonds to a metal, even when the partner lies outside the selection; include the partner or move the boundary.
- Place one cap hydrogen on the kept atom of each cut bond, 1.09 Å along the old bond. Name it atom `HL` in residue `LKH` (chain `L`), and its parent atom is frozen automatically.
- Check that each boundary atom has the intended valence and that each cut bond has exactly one cap hydrogen.
- In the reactant, intermediates, and product, list the same atoms in the same order. Decide the selection and the caps once and apply them to every state; do not cut each state separately.
- After cutting, count the charge and the multiplicity again, and inspect the boundary before any minimum-energy path (MEP) or Hessian calculation.
- Covalently bound cofactors, modified residues, metal sites, and boundaries that do not fit these rules need hand edits after the automatic extraction.

## Compute the whole enzyme without extraction

You can also follow a reaction path on the whole enzyme structure without cutting out a cluster model. This is limited to the minimum energy path (MEP) search with GSM or DMF in [`path-opt`](path-opt.md) / [`path-search`](path-search.md); a transition state (TS) with one imaginary mode cannot be obtained.

(freeze-atoms-and-restraints)=
## Freeze atoms and restrain distances

Freezing keeps an atom in place by setting its force to zero. A restraint pulls the distance between two atoms toward a target with a harmonic spring. In an extracted model, freezing the parent atoms of the cap hydrogens keeps the boundary from deforming during optimizations, path searches, and IRC (intrinsic reaction coordinate).

### Three ways to freeze atoms

- **`--freeze-links/--no-freeze-links`** (default on) freezes the parent atoms of the cap hydrogens that `extract` added. It works on PDB and mmCIF input. XYZ and GJF input has no `LKH` residue, so pass a PDB with the same atoms with `--ref-pdb` to use it there; the coordinates still come from `-i`. The reference must match the element order. When both structures are PDB or mmCIF, their atom names must also match in order. `path-search` does not use `--ref-pdb` for this, so give it `--freeze-atoms` for XYZ and GJF input. `sp` does not freeze these atoms automatically.
- **`--freeze-atoms 'i,j,k'`** takes 1-based atom numbers and works with any input format. In `all` with `-c`, use the atom numbers of the original input; they are mapped onto the extracted model. Other commands use the numbering of the structure you pass.
- **YAML `geom.freeze_atoms`** (passed with `--config`) suits a long list, or a list you keep with the rest of the settings.

```bash
pdb2reaction extract -i complex.pdb -c 'A:GPP:301,A:SAM:302' -l 'GPP:-3,SAM:1' -o model.pdb
pdb2reaction opt -i model.pdb -l 'GPP:-3,SAM:1' -m 1   # the parents of the cap hydrogens are frozen
pdb2reaction tsopt -i ts_candidate.xyz -q 0 -m 1 --freeze-atoms '12,15,28,29,42'
```

```yaml
geom:
  freeze_atoms: [12, 15, 28, 29, 42]   # 1-based
```

A run freezes the union of the three lists. All three work in `all`, `opt`, `tsopt`, `freq`, `irc`, `path-opt`, `path-search`, `scan`, `scan2d`, and `scan3d`, except that `--freeze-links` freezes nothing in `path-search` for XYZ and GJF input; `sp` takes only `--freeze-atoms` and YAML.

### What freezing does

- Frozen atoms get zero force in `opt`, `tsopt`, `scan`, `freq`, `irc`, and the GSM (growing string method) path search.
- Frozen atoms are left out of the Hessian, so `freq` runs a partial Hessian vibrational analysis (PHVA) on the movable atoms. For the rigid motions that are removed, see [Rigid modes with frozen boundaries](freq.md#rigid-modes-with-frozen-boundaries).
- The DMF (direct max flux) path search (`--mep-mode dmf`) holds frozen atoms with a harmonic restraint instead (k = 300 eV/Å²), so they can move slightly; see the [`path-opt` notes](path-opt.md#notes).

### Restrain a distance

`--distance-restraint` adds a harmonic restraint between two atoms. Give `(i, j, target)` with the target in Å, or `(i, j)` to keep the starting distance.

```bash
pdb2reaction opt -i input.pdb -q 0 -m 1 \
    --distance-restraint '[(1,5,2.0)]' --restraint-k 20.0 --out-dir ./result_opt_rest
```

- Atom numbers are 1-based; `--zero-based` counts from 0. `--restraint-k` sets the force constant (default 300 eV/Å²).
- In `scan`, `scan2d`, and `scan3d`, `--restraint-k` is the force constant of each step (eV/Å² for distances, eV/rad² for angles) and takes priority over YAML `bias.k`. Each stage restrains only its own pairs. In `all`, pass the same value with `--scan-restraint-k`. For the format of the scan lists, see {ref}`Scan-list spec <scan-list-spec>`.
- The energies in `result.json` (`opt --out-json`) and in the scan results leave out the energy of the restraint.

## Notes

- **GJF coordinates**: use `Units=Bohr` or `Units=AU` for Cartesian coordinates in bohr. Å is the default. GJF outputs use the same unit as their input template.
- **300 atoms** is a rule of thumb for DFT, not a limit in the code. GPU memory does not follow from the atom count alone; measure {ref}`GPU memory <troubleshooting-gpu-memory>` on a short trial with the same settings.
- **Chain column**: the bundled PDB has an empty chain column; in such a PDB, give residues by name or by number. In a PDB with chains, write each residue as [chain:name:number](cli-conventions.md#residue-selectors), such as `-c 'A:TYR:44'`.
- **Same atoms in every input**: inputs with different atom counts or order stop with `[multi] Atom count mismatch` or `[multi] Atom order mismatch`.
- **`--no-freeze-links`** is for diagnostic runs that let the boundary relax on purpose. Keep `--freeze-links` on for production runs.

## See also

- [`extract`](extract.md) — extraction options, cap hydrogens, and non-standard residue names
- [`all`](all.md) — the full workflow; extracts the model with `-c`
- [`opt`](opt.md) — optimization with distance restraints
- [`scan`](scan.md) — staged scans with restraints
- [`freq`](freq.md) — PHVA and rigid modes with frozen atoms
- [Tips for studying reaction mechanisms](mechanism-tips.md) — when to enlarge the model
- [Validate the MLIP TS structure with DFT](dft-backend.md) — keeping the model small enough for DFT
- [Common options and selectors](cli-conventions.md) — residue and atom selectors
- [YAML Reference](yaml-reference.md) — `geom.freeze_atoms` and the other settings
- [Troubleshooting](troubleshooting.md) — extraction errors
- [Glossary](glossary.md) — active-site model, cluster model, cap hydrogen
