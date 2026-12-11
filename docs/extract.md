# `extract` (cut out the active-site cluster model)

`extract` cuts the residues around a substrate out of a protein–ligand PDB/mmCIF file, caps each cut bond with a hydrogen, and counts the charge of the resulting cluster model.

---

## What it is for

* **Building a cluster model**: make the active-site model that `all`, `opt`, `tsopt`, and the other commands compute on.
* **Cutting several states the same way**: give reactant and product structures with the same atom order in one run, and every model gets the same residues and the same boundary.
* **Handling non-standard residues**: register residue names from MCPB.py or similar tools as amino acids with `--modified-residue`.

To choose how large the model should be, see [Building the cluster model](model-setup.md).

---

## Examples

The input needs [every hydrogen](getting-started.md#1-prepare-the-complex-structure).

### 1. Select by residue ID with a total ligand charge

Give the substrate as chain:name:number and its total charge as one number.

```bash
pdb2reaction extract -i complex.pdb -c 'A:GPP:301' -o model.pdb -l -3 --out-json
```

A successful run exits with code 0, and the console prints `[extract] Atoms after truncation: N` and `[extract] Link-H to add: M`. The model has N + M atoms, M of them cap hydrogens. The charge is on the line `[extract] Total active site model charge`. Open `model.pdb` in a viewer and check that the residues of the reaction are in the model. Pass `model.pdb` to the next command with this total charge as `-q`.

### 2. Substrate given as a PDB file

Pass a PDB file of the substrate as the center, with a charge for each residue name.

```bash
pdb2reaction extract -i complex.pdb -c substrate.pdb -o model.pdb -l 'GPP:-3,SAM:1'
```

The substrate file must have the same coordinates as the complex (within 0.001 Å).

### 3. Select by residue name

Name the residues; every residue with that name is a center.

```bash
pdb2reaction extract -i complex.pdb -c 'GPP,SAM' -o model.pdb -l 'GPP:-3,SAM:1'
```

### 4. Several structures in one run

List the reactant and product after one `-i`; both get the same residues and caps, written as one multi-MODEL PDB.

```bash
pdb2reaction extract -i complex_R.pdb complex_P.pdb -c 'A:GPP:301,A:SAM:302' \
    -o model_multi.pdb -l 'GPP:-3,SAM:1'
```

Pass `-o model_R.pdb -o model_P.pdb` instead to get one file per input.

(extract-modified-residue)=
### 5. Non-standard residues (`--modified-residue`)

Tools such as Amber's MCPB.py give metal-coordinating residues non-standard names (`HD1`, `HE1`, `CM1`, `AP1`). `extract` keeps the main chain of these unrecognized residues and prints the following warning:

```text
[extract] WARNING: Residue HD1 83 may be an amino acid (has N, CA, C, O) but is not recognized as a standard residue name. Backbone truncation was not applied. Consider preparing the active site model manually.
```

Register the names as amino acids; `NAME:charge` sets the charge, and a bare `NAME` counts as 0.

```bash
pdb2reaction extract -i complex.pdb -c 'A:SUB:301' -o model.pdb \
    --modified-residue 'HD1,HE1'
```

`NAME:charge` also overrides a built-in charge for this run (`LYS:0` for a neutral lysine). The names in the [appendix](#amino-acids), including phosphorylated residues and D-amino acids, are already built in and need no registration. When `--modified-residue` is not enough, [build the model by hand](model-setup.md#building-or-auditing-a-cluster-model-manually).

---

## How it works

1. **Centers**: `-c` lists the substrate, cofactors, and metals. Each entry is a residue selector, from the most specific `A:TYR:44` (chain:name:number) through `A:SAM`, a name such as `SAM`, or a number, to a PDB/mmCIF file of the substrate. `--selected-resn` adds residues in the same forms without starting a distance search. A warning names any of these residues left without atoms after truncation.
2. **Neighbors**: a residue joins the model when one of its atoms lies within `-r` (default 2.6 Å) of a center atom. Waters count unless `--no-include-h2o` is given, and with `--exclude-backbone` contacts through amino-acid main-chain atoms are skipped except at proline ring atoms and their hydrogens. The model also includes the N-side neighbors of selected prolines and, without `--exclude-backbone`, the two residues peptide-bonded to an amino acid whose main-chain atom touches a center. The disulfide partners (S–S ≤ 2.5 Å) of all selected cysteines are then added.
3. **Main-chain cuts**: a run of consecutive amino acids keeps its internal main chain and is cut at both ends so that each end stops at CA; a residue whose neighbors are not in the model is cut at CB and keeps only its side chain. Amino acids in `-c` follow the same rule; at the default `-r` the residues peptide-bonded to them join, so the centers keep all their atoms. PRO, HYP, and DPR keep their rings, and ACE retains its carbonyl. With `--exclude-backbone`, the main chain is removed outside the peptide bonds between `-c` residues and the groups that keep proline rings and ACE caps intact. Waters and non-amino-acid residues are never cut.
4. **Cap hydrogens**: each cut bond from a retained carbon to a removed heavy atom gets a hydrogen 1.09 Å from the carbon along the old bond. The caps are written after a `TER` record as `HETATM` atoms `HL` in residue `LKH`, chain `L`.
5. **Charge**: amino acids and ions take their charges from built-in tables, waters are 0, and other residues are 0 unless `-l` gives them a charge.

### Charge summary

`-l` takes either a mapping such as `'GPP:-3,SAM:1'` or one number. Unknown residues are those that the appendix does not list as amino acids, ions, or waters. A number is split evenly over the unknown residues in `-c`, or over all unknown residues when `-c` has no unknown residue; in example 1, all of −3 goes to GPP. With a mapping, unknown residues that are not listed stay 0. The console prints the protein, ligand, and ion charges and then `Total active site model charge`. With several inputs, the summary is for the first one.

### Several structures

With several inputs, each structure selects its residues, and the union of the selections is applied to every structure, so all models have the same atoms and the same caps. Each model keeps its own coordinates. The console prints `[extract:multi] Atoms after truncation (model k): N` for each model and `[extract:multi] link-H targets common across models: M` once.

(link-hydrogen-and-frozen-atoms)=
### Cap hydrogen and frozen atoms

`opt`, `tsopt`, `freq`, `irc`, `path-opt`, `path-search`, `scan`, `scan2d`, `scan3d`, and `all` freeze the parent atoms of the cap hydrogens by default (`--freeze-links`; `sp` does not), so the boundary keeps its geometry during optimizations and path searches:

* **Forces**: frozen atoms get zero force.
* **Hessian**: frozen atoms are left out of the Hessian.
* **Vibrational analysis**: with frozen atoms, `freq` runs PHVA (partial Hessian vibrational analysis) on the movable atoms.

`--freeze-atoms` and YAML `geom.freeze_atoms` (1-based) add more atoms; all lists are combined. See {ref}`Freeze atoms and restrain distances <freeze-atoms-and-restraints>`.

---

## Output files

```text
./
├─ model.pdb     # cluster model; cap hydrogens follow a TER record
├─ model.cif     # mmCIF companion when applicable
├─ result.json   # with --out-json, next to the first output file
└─ summary.json  # same content as result.json (with --out-json)
```

| Inputs | `-o` | Output |
| --- | --- | --- |
| One | not given | `model.pdb` |
| Several | not given | `model_<input name>.pdb` for each input, with suffixes such as `_01` and `_02` when names repeat |
| Several | one path | one multi-model file |
| Several | one path per input | one file per input |

Use a `.cif` or `.mmcif` output path for an mmCIF file. For a nonempty PDB model, `extract` also writes a `.cif` with the original identifiers for mmCIF input or for a PDB that has 10,000 or more residues, 99,999 or more atoms, values beyond the PDB field widths, repeated atom names within a residue, or residue IDs that differ only by segment ID (segID). For a PDB with alternate locations or several models, the same rules apply to the chosen conformers of the first model. The companion replaces a `.pdb` suffix with `.cif` or appends `.cif` to other PDB output names. An empty model written directly as mmCIF contains a data block without atom records.

Any other number of `-o` paths stops with an error. The output and any companion CIF must use different files from the inputs and any center or selected-residue structure. Missing parent directories are created. `result.json` holds the atom counts, the charges, and the settings used; see [JSON Output Reference](json-output.md).

---

## Main options

| Option | Type | Default | Description |
| --- | --- | --- | --- |
| `-i, --input` | path(s) | (required) | Protein–ligand PDB/mmCIF files. List several after one `-i`, or repeat `-i`; they must have the same atoms in the same order |
| `-c, --center` | text | (required) | Center residues or a PDB/mmCIF file of the substrate (e.g. `'A:TYR:44,A:SAM:301'`) |
| `-o, --output` | path(s) | see [Output files](#output-files) | Output path(s) for PDB or mmCIF |
| `-r, --radius` | float | `2.6` | Distance cutoff (Å) around center atoms. `0` adds no neighbors by distance (see [Notes](#notes)) |
| `--radius-het2het` | float | `0` (off) | Second cutoff (Å), excluding C, H, and D on both sides |
| `--selected-resn` | text | `""` | Residues to add without a distance search, in the same forms as `-c` |
| `--include-h2o/--no-include-h2o` | flag | `True` | Include waters (HOH, WAT, H2O, DOD, TIP, TIP3, SOL) |
| `--exclude-backbone/--no-exclude-backbone` | flag | `False` | Remove main-chain atoms, retaining proline rings, ACE caps, and the main chain between peptide-bonded `-c` residues |
| `--add-linkh/--no-add-linkh` | flag | `True` | Add cap hydrogens on retained carbons at cut bonds |
| `--modified-residue` | text | `""` | Residue names to treat as amino acids, as `NAME` or `NAME:charge` |
| `-l, --ligand-charge` | text | `None` | Total charge of the unknown residues (ligands), or charge per residue name (e.g. `'GPP:-3,SAM:1'`) |
| `--out-json/--no-out-json` | flag | `False` | Write `result.json` and `summary.json` |

See the [generated CLI reference](reference/commands/extract.md) for every option.

---

## Notes

* **`-r 0`** disables radius-based expansion: the model is built from the `-c` and `--selected-resn` residues, plus the disulfide partners and the N-side neighbors of prolines. `--radius-het2het` has its own cutoff.
* **Model size**: check for your system that the result does not change when [the model grows](model-setup.md#make-the-model-larger). A larger `-r` costs more and does not always improve accuracy.
* **Names match everywhere**: a name such as `TYR` selects every TYR in every chain, with a warning when there is more than one.
* **`TYR:44` means chain TYR**: with two fields the first is always the chain, and the second is a number or a name, so write `A:TYR:44`. In a PDB with an empty chain column, use the name or the number alone.
* **One form per list**: a list that mixes names and numbers, such as `'SAM,44'`, stops with an error.
* **Boundary warnings**: when a cut bond between nonmetal atoms has no cap position, `extract` warns and writes the model. `all` stops before the calculations. Check the listed bonds, caps, and charge, or build the model by hand.
* **Same atoms in every input**: inputs with different atom counts or order stop with `[multi] Atom count mismatch` or `[multi] Atom order mismatch`.
* **Element columns**: if PDB columns 77–78 are blank, `extract` infers the element from the atom and residue names.
* **Alternate locations (altLoc)**: `extract` keeps one conformer per residue; the rule is in {ref}`mmCIF and large structures <mmcif-input>`.
* **Built-in residue names** follow Amber/CHARMM. If a PDB residue shares a name with a different chemical component, give the intended charge with `--modified-residue NAME:charge`.

---

## See also

* [Building the cluster model](model-setup.md) — make the model smaller or larger, and freeze atoms
* [all](all.md) — the full workflow; runs `extract` with `-c`
* [path-search](path-search.md) — minimum-energy path (MEP) search on the extracted model
* [scan](scan.md) — staged scan on the extracted model
* [add-elem-info](add-elem-info.md) — write element symbols to a PDB file
* [Common options and selectors](cli-conventions.md) — residue selectors and charge
* [Troubleshooting](troubleshooting.md) — extraction errors
* [Glossary](glossary.md) — active-site model, cluster model, cap hydrogen

## Appendix: PDB naming requirements and reference lists

Use this appendix when `extract` classifies a residue or assigns a charge wrongly because of non-standard residue or atom names. With standard PDB names you can skip it.

```{important}
`extract` recognizes amino acids, ions, waters, and main-chain atoms by their PDB residue and atom names. Inputs must follow the standard PDB chemical-component names.
```

### Amino acids

Residue names treated as amino acids, with their nominal charges. These names determine which residues get main-chain cuts and amino-acid charges.

**Standard 20** (charges reflect physiological pH):

- Neutral: `ALA`, `ASN`, `CYS`, `GLN`, `GLY`, `HIS`, `ILE`, `LEU`, `MET`, `PHE`, `PRO`, `SER`, `THR`, `TRP`, `TYR`, `VAL`
- Positive (+1): `ARG`, `LYS`
- Negative (−1): `ASP`, `GLU`

**Protonation / tautomer variants** (Amber / CHARMM style): `HIP` (+1, fully protonated His), `HID` (0, Nδ-protonated His), `HIE` (0, Nε-protonated His), `ASH` (0, neutral Asp), `GLH` (0, neutral Glu), `LYN` (0, neutral Lys), `ARN` (0, neutral Arg), `TYM` (−1, deprotonated Tyr phenolate).

Charges follow residue names, so `HIS`, `HID`, and `HIE` count as 0 even when both ring nitrogens carry H. This gives the correct total when His has taken a proton from the ligand and the ligand charge reflects the transfer. For a cationic His, use `HIP` or set the total charge with `-q`.

**Phosphorylated:** dianionic (−2) `SEP`, `TPO`, `PTR`; monoanionic (−1) `S1P`, `T1P`, `Y1P`; phospho-His (phosaa19SB) `H1D` (0), `H2D` (−1), `H1E` (0), `H2E` (−1).

**Cysteine variants:** `CYX` (0, disulfide), `CSD` (−1, sulfinic acid), `OCS` (−1, cysteic acid), `CYM` (−1, deprotonated Cys).

**Lysine variants / carboxylation:** `MLY` (+1), `KCX` (−1, Nz-carboxylic acid).

**D-amino acids** (19): `DAL`, `DAR`, `DSG`, `DAS`, `DCY`, `DGN`, `DGL`, `DHI`, `DIL`, `DLE`, `DLY`, `MED`, `DPN`, `DPR`, `DSN`, `DTH`, `DTR`, `DTY`, `DVA`.

**Other modified:** `CGU` (−2, γ-carboxy-glutamate), `CGA` (−1), `PCA` (0, pyroglutamate), `MSE` (0, selenomethionine), `OMT` (0, methionine sulfone), `HYP` (0, hydroxyproline); also `ASA`, `CIR`, `FOR`, `MVA`, `IIL`, `AIB`, `HTN`, `SAR`, `NMC`, `PFF`, `NFA`, `ALY`, `AZF`, `CNX`, `CYF` (all 0).

**N-terminal variants** (`N` prefix): `NALA` (+1), `NARG` (+2), `NASP` (0), `NGLU` (0), `NLYS` (+2), … plus `ACE` (0), `NTER` (+1, generic).

**C-terminal variants** (`C` prefix): `CALA` (−1), `CARG` (0), `CASP` (−2), `CGLU` (−2), `CLYS` (0), … plus `NHE` (0), `NME` (0), `CTER` (−1, generic).

Amber terminal names such as `NALA` are treated as the standard residue for extraction and kept in the output PDB. A retained N terminus with `H1`–`H3` (or `HT1`–`HT3` in CHARMM) adds +1. For proline and hydroxyproline (`HYP`, `NHYP`), two terminal hydrogens suffice, for example `H2` and `H3` or `HN1` and `HN2`. A retained C terminus with `OXT` or `OT2` adds −1.

### Main-chain atoms

Atom names treated as the main chain of an amino acid. Step 3 describes which of these atoms `--exclude-backbone` retains:

```
N, C, O, CA, OXT, OT1, OT2, H, H1, H2, H3, HT1, HT2, HT3, HN, HN1, HN2, HA, HA2, HA3
```

### Ions

Ion residue names and their formal charges:

| Charge | Residue names |
|---|---|
| +1 | `LI`, `NA`, `K`, `RB`, `CS`, `TL`, `AG`, `CU1`, `K+`, `NA+`, `NH4`, `H3O+`, `H3O`, `HE+`, `HZ+` |
| +2 | `MG`, `CA`, `SR`, `BA`, `MN`, `FE2`, `CO`, `NI`, `CU`, `ZN`, `CD`, `HG`, `PB`, `BE`, `PD`, `PT`, `SN`, `RA`, `YB2`, `V2+` |
| +3 | `FE`, `AU3`, `AL`, `GA`, `IN`, `CE`, `CR`, `DY`, `EU`, `EU3`, `ER`, `GD3`, `LA`, `LU`, `ND`, `PR`, `SM`, `TB`, `TM`, `Y`, `PU` |
| +4 | `U4+`, `TH`, `HF`, `ZR` |
| −1 | `F`, `CL`, `BR`, `I`, `CL-`, `IOD` |

### Waters

Water residue names (included by default with `--include-h2o`, charge 0):

```
HOH, WAT, H2O, DOD, TIP, TIP3, SOL
```
