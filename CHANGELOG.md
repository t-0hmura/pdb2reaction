# Changelog

All notable changes to **pdb2reaction** will be documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/).

## [Unreleased]

## [0.13.1] — 2027-01-02

### Fixed

- `all -c ... -q <charge>` stopped with a residue-composition error even when an explicit total charge was supplied; explicit `-q`/`--charge` overrides now emit a warning and proceed using the specified charge.
- `all --resume --dft` (or `--thermo`) on a run completed without those stages skipped every segment with exit code 0 and overwrote `summary.json` as `partial`; `--resume` now restarts from the first segment missing a requested post-processing stage.
- `all` rejected repeated `--scan-lists` flags even though `scan` accepts them; `all` now accepts both grouped (`--scan-lists s1 s2`) and repeated (`--scan-lists s1 --scan-lists s2`) stage flags.

## [0.13.0] — 2027-01-01

### Breaking changes

- When inferring charges from PDB or mmCIF inputs, standard amino acids and catalogued residues now require their expected atom composition. Any mismatch stops with an error and asks for `-q` or `-l` instead of assuming a default charge.
- `tsopt` now exits with status 1 instead of 0 when the optimized structure relaxes to a minimum (`n_imag = 0`).
- `--stop-plateau` is now enabled by default in TS optimization (`tsopt` and the TS stage of `all`, disabled with `--no-stop-plateau`). Once both force criteria pass on a flat energy surface, optimization stops and validates the saddle order with an exact Hessian; `n_imag = 1` counts as converged.
- Passing integer atom indices (such as `--freeze-atoms` or `--scan-lists`) with a PDB that contained alternate locations now stops with an error, because dropping alternate locations shifts atom numbering. Run `fix-altloc` first or use residue/atom selectors.
- The unused UMA keys `max_neigh`, `radius`, and `r_edges` have been removed. Use `uma_inference_settings` and `uma_overrides` instead.
- `trj2fig -r none --unit hartree` now writes two CSV columns (`frame`, `energy_hartree`) instead of duplicating `energy_hartree`.

### Added

- `uma_inference_settings` and `uma_overrides` in YAML and the Python API to pass settings directly to `fairchem.core`.
- `extract` warns when a missing chain break (loop gap) borders the extracted cluster.
- `trj2fig` and `energy-diagram` back up an existing `summary.json` to `summary.json.bk` with a warning before overwriting.

### Changed

- Restrained `opt` (`--distance-restraint`), `scan`, `scan2d`, and `scan3d` now write restraint-free energies in output XYZ comments instead of energies with the harmonic bias.
- Exact TS mode matching and `--flatten` mode tracking now use mass-weighted eigenvectors consistently.
- IRC now reports an accepted gradient convergence instead of a predictor step-limit stop, checks the largest gradient component in addition to RMS gradient for inflection points in large models, and flips TS-only `irc_plot.png` / `irc_plot_all.png` when needed to match the R → TS → P energy-diagram order.
- 1D/2D/3D scan plots unwrap dihedral axes across ±180° while keeping raw angles in the data tables.
- `--backend dft` now inherits `calc.solvent` and compatible `calc.solvent_model` settings.
- GJF coordinate output keeps at least 6 decimal places for all inputs, and nonlinear rotational symmetry numbers default to a 0.01 Å tolerance.

### Fixed

- `path-search` dropped outer intervals without bond changes and mishandled bridge re-tagging and `kinklimit`. Outer conformer intervals are now preserved and segment tracking is fixed.
- `redund` and `dlc` coordinates used an unsquared SVD threshold, could leak rigid motion on linear bends, and failed on linear molecules or isolated 3-fragment systems. These are fixed.
- L-BFGS could produce NaNs on zero-step updates or corrupt its history; `--flatten` could lose state after OOM recovery or omit trajectories with `--dump`; Dimer ignored `--stop-plateau`. These are fixed.
- `scan2d` and `scan3d` mis-scaled mixed distance/angle axes in RBF interpolation, and two-sided 1D scans could fail to restore the starting geometry. Both are fixed.
- `dft` could ignore `freeze_atoms` or fail on open-shell `wb97m-v`, `rhf`/`uhf`, and open-shell IAO localization. These are fixed.
- PDB files with 5-digit residue numbers or >9,999 residues, XYZ files with trailing blank lines, `all --refine-path --resume-segment`, failed-run `summary.json` output, and `trj2fig` parent directory creation could fail. All are fixed.

## [0.12.0] — 2026-12-28

### Breaking changes

- `extract` and `all` choose the residues of the cluster model by rule (contacts of the centers, then their salt-bridge, metal and hydrogen-bond partners), with at most 500 atoms, instead of by a radius of 2.6 Å. Giving `-r`, `--radius-het2het` or `--exclude-backbone` selects by radius as before.
- The structures in `segments/seg_XX/` are named `seg_XX_reactant`, `seg_XX_ts` and `seg_XX_product` instead of `reactant`, `ts` and `product`.
- The MACE model names `small`, `medium` and `large` are refused, because the two packages read them as different models. Use `off:small` (MACE-OFF23) or `mp:small` (MACE-MP).
- `--solvent` with `aimnet2-pd` is an error, because the model already includes THF.

### Added

- `extract` and `all` have `--selection`, `--max-atoms` and `--min-atoms`.
- The Colab notebook has a choice between the rule and the radius, with the rule as default.
- With `--thermo`, `all` reports the number of imaginary modes of R and P.

### Changed

- Static figures are drawn with matplotlib. Chrome and Kaleido are no longer needed.
- Fewer model evaluations: analytical Hessians skip frozen atoms, a `--calc-file` calculator evaluates each structure once, and `all` reuses the energies and Hessians of its stages.

### Fixed

- Free energies: a mode between −5 and 0 cm⁻¹ was left out, while one between 0 and 5 cm⁻¹ was counted. Both now count with their absolute value.
- IRC: large models were reported as converged midway, and a branch could end on a slope.
- `all` from a TS: R and P were named by the energies before the endpoint optimization.
- `all --no-preopt` relaxed every structure except the first even when their frozen atoms already coincided.
- DMF: frozen atoms could move, which lowered the barrier.
- `scan2d` could start a point from the structure on the other side of the grid. `scan` did not cover a requested dihedral range.
- `scan3d` treated dihedrals such as 179° and −179° as far apart when it chose the nearest starting structure.
- A scan of a distance between frozen atoms was reported as successful. It is now an error.
- `--flatten` could remove the mode being followed when no reference mode was given.
- Dimer: the direction hardly rotated when many atoms were frozen.
- `redund` and `dlc` coordinates: molecules held together only by hydrogen bonds were reported as converged too early.
- Finite-difference Hessians in single precision lost accuracy far from the origin (six times larger errors at 50 Å).
- UMA tasks other than `omol` received a spin multiplicity.
- `extract`: waters that share a residue number were taken as one residue, atoms listed after other residues were lost, and an mmCIF file with rows out of order gave models with missing residues.
- PDB files with wrapped residue numbers: `--freeze-atoms` and `--scan-lists` acted on other atoms.
- `all`: after a refused `--resume`, the correct command failed too.

## [0.11.1] — 2026-12-27

### Fixed

- GSM regression fixed.

## [0.11.0] — 2026-12-25

### Breaking changes

- With `--solvent` on an MLIP backend, the `--dft` single-point calculations of `all` now use the same solvent (SMD) by default instead of the gas phase. `--dft-solvent` selects another solvent, and `--dft-solvent none` keeps the gas phase. If PySCF does not recognize the solvent name, the run stops before the calculation.
- `all --resume` and `--resume-segment` no longer accept output directories from earlier versions, because energies may not be comparable.

### Added

- MLIP weights can now be loaded from shared directories listed in the environment variable `PDB2REACTION_MODEL_DIR` (`:`-separated). For UMA, ORB, MACE and AIMNet2, a downloaded model file in `<dir>/<backend>/` or `<dir>/` is loaded from there, without a download or, for UMA, a Hugging Face login; other models are downloaded as before. The run prints `[backend] Using local weights: <path>`, and the model name in the output does not change.

### Fixed

Calculation:

- GSM: incorrect climbing-image tangent when atoms are frozen.
- DMF: frozen atoms of the intermediate images restrained to their positions in the initial path instead of the end structures; atoms swapped when the end structures list the elements in different orders (now an error).
- TS optimization: rotation of the whole structure followed when fewer than three atoms are frozen; `--flatten` skipped after a plateau stop with a reaction mode from the MEP; `--stop-plateau` ignored with `verify_saddle: false`.
- Internal coordinates (`--coord-type dlc`, `redund` and `tric`) with frozen atoms: false convergence at structures that are not minima, or a stop with an error. The coordinates now include the Cartesian coordinates of the movable atoms (HDLC), and convergence is also checked on their Cartesian forces.
- `--coord-type tric`: undefined rotational coordinates for linear fragments.
- `path-opt` and `path-search` with `--coord-type dlc`: coordinates mixed between end structures with different bonds, which could produce a converged path with an incorrect barrier.
- Thermochemistry: linear molecules such as CO2 treated as nonlinear, which changed their Gibbs energy. Molecules with all atoms within 0.01 Å of a single line are now treated as linear.
- DFT: missing effective core potentials (ECPs) with basis sets such as LANL2DZ, cc-pVTZ-PP and def2 (Ce to Lu), which produced meaningless energies. The matching ECPs are now applied, and the run stops when PySCF lacks the required ECP.
- `path-search` with three or more inputs: conformational changes counted across inputs, which could end the search too early; first frame of each later pair missing in `mep_w_ref.pdb`.
- Hessian-based `opt` with AnySolv: stop with an error.

`all`:

- Energies of different conditions mixed after `--resume` with another `--solvent` (now an error) or `--resume-segment` with another temperature, pressure or DFT setting.
- Zero barrier with `--tsopt` and `irc.forward: false` or `irc.backward: false` (now an error).
- Incorrect intermediate and product energies in the MEP energy diagram, and values of one segment reported for the full reaction in `summary.log`.
- Two inputs with the same file name and no element column confused.
- DFT grid level or solvent given only in `dft.pyscf` rejected.
- Reason not printed when a stage rejects an option.

Structures and charges:

- Heme iron and hydrogens such as `HO5'` and `1HG2` read as other elements in PDB files without an element column.
- Error for PDB files whose atom count differs from the `MASTER` record.
- Incorrect charge of N termini with hydrogens `H`, `H2` and `H3` (now +1), of residues that keep no atoms or only their main chain (now 0), and of `EU` (now +2; `EU3` is +3).
- `extract`: two overlapping link hydrogens on `AIB`; massless site of four-point waters kept; atoms swapped between mmCIF inputs whose names differ only after the fourth character (now an error).

## [0.10.3] — 2026-12-18

### Fixed

- Previously, the `extract` warning for a HIS, HID or HIE with both HD1 and HE2 suggested HIP or `-q`, although counting it as 0 gives the correct total when the His took a proton from the ligand and the ligand charge is the one before the transfer. The warning now says that the residue was counted as 0 by its name and that HIP counts +1.

## [0.10.2] — 2026-12-12

### Fixed

- Previously, a PDB with several MODELs was renumbered from 1 in chain A in the output PDB, and an extra `.cif` was written. The first model now keeps the input's chain IDs and residue numbers.
- Previously, PDBs whose atom serials or residue numbers overflow their columns were read as alternate locations, so atoms were dropped or renamed, and `--ref-pdb` failed with an altLoc PDB. These inputs are now read correctly, and `fix-altloc` stops with an error on such a file instead of writing a wrong one.
- Previously, when the alternate locations of a residue were different residue types (such as CYS and CSO), the atoms of both were kept. Now only the chosen residue is kept.
- Previously, a PDB with non-UTF-8 bytes in its header stopped `fix-altloc` and the calculation commands. Such PDBs are now read.
- Previously, `extract` added a link hydrogen only at four fixed atom pairs, so carbons cut elsewhere (in ACE and NME caps, between HETATM residues, in residues such as AIB) were left uncapped. Every cut carbon now gets a link hydrogen.
- Previously, `extract` could cut the S–S bond of a disulfide, an ACE kept before a proline lost atoms, `--exclude-backbone` dropped a proline touched only through its ring, deuterium counted as a heteroatom for `--radius-het2het`, and `-r 0` did not turn off the radius expansion. These are fixed, and a GLY added with `--selected-resn` that ends up with no atoms is now warned about.
- Previously, with several inputs, `extract` could still cut the model at the ring N of a proline that followed another proline. This is now fixed for several inputs too.
- Previously, the CHARMM terminal names (HT1–HT3, HN1/HN2, OT1/OT2) did not count the terminal charges, and the methyl hydrogens of ACE, NME and CT3 caps were counted as a charged N terminus. Both are now counted correctly.
- Previously, a HIS, HID or HIE with H on both ring nitrogens was counted as 0 without notice. It is still counted by its name, and a warning now names the residue (use HIP or `-q` for a cationic His).
- Previously, residues told apart only by segID collided in the charges, `A:SER:60` also selected 60A, `-c 'SAM,A:3'` stopped with an error, residue names that start with a digit were read as numbers, and NHYP, NTER/CTER, four-letter Amber terminal names and mixed-case or long mmCIF residue names were misread. These selections and charges are now correct.
- Previously, residue numbers that wrap at 10000 in MD snapshots merged distant waters, B-factors of 1000 shifted the element column (Fe read as F), mmCIF chains longer than 9999 residues lost peptide bonds, waters numbered like an altLoc residue were dropped, mmCIF without `auth_seq_id` split ligands into one residue per atom, residue −1000 and six-digit serials were misread, and elements were misread without the element column. These inputs are now read correctly.
- Previously, `-o model.cif` deleted its own output and unrelated `.cif` files, quoted `~` paths failed, a second `-o` for one input was ignored, inputs with the same file name stopped `extract` and `all`, and link-hydrogen serials above 99999 overflowed their column. Outputs are now kept and numbered apart (`model_x_01.pdb`), and two `-o` paths for one input are an error.

## [0.10.1] — 2026-12-11

### Fixed

- Previously, `extract`, `all` and the other commands renumbered the residues in the output PDB from 1 in chain A when the input PDB had alternate locations (altLoc), so TRP 143 of 3BWM became TRP 142. The input is now read as `fix-altloc` writes it, so the output PDB keeps the input's chain IDs and residue numbers, and the extra `.cif` file is no longer written.
- Previously, when the residue added before a selected proline or hydroxyproline was itself a proline or hydroxyproline, `extract` did not add the residue before it, so the model was cut at its ring N. That residue is now added.

## [0.10.0] — 2026-12-10

### Breaking changes

- UMA and ORB models are compiled only with `--compile` or `calc.compile_model: true`; 0.9.0 compiled them by default. On a 205-atom cluster model the compiled runs were slower (57.9 s instead of 32.2 s for 60 optimization cycles, 55.0 s instead of 30.6 s for 40 IRC steps), mostly in the finite-difference Hessian.
- IRC approximates the Hessian products of the EulerPC predictor and corrector in a Krylov basis (tolerance 1e-8) and falls back to the exact loops when the approximation does not converge; `PYSIS_IRC_KRYLOV=0` restores the exact loops. Large Hessians gain most; for a 984-coordinate Hessian the time was unchanged, and in 14 test reactions the endpoint energies changed by less than 0.003 kcal/mol.
- RS-P-RFO solves both RFO subproblems with the secular equation in every step, including roots next to a pole, instead of falling back to a dense eigendecomposition. Steps agree with the dense solver to about 1e-11; in two test TS searches the TS energies changed by at most 0.022 kcal/mol.
- GSM picks the climbing images from the energies of the last force evaluation instead of evaluating every image again after each reparametrization. Path optimization took 19–41 % less time in 15 test reactions; the chosen images, and with them the MEP, can change.

### Changed

- Faster steps with unchanged results: active-atom indices are found in O(N), the TS-BFGS update reuses the eigendecomposition of the previous step, frequency analysis detects the point group while the Hessian runs, and trajectories and vibrational-mode files are written without being read back (same bytes).
- With `--compile`, compiled UMA and ORB models get finite-difference batches of one size, so they do not compile again inside a Hessian.
- The Colab notebook no longer pins the runtime and installs ORB into its own Python 3.12 environment on newer runtimes. The GUI follows Colab's light or dark theme, grows with the page, draws trajectory bonds per frame, and has a Cartoon toggle in Results.
- The agent skills use date-and-sequence job names, describe success as the final TS and endpoint optimizations plus the requested outputs (IRC convergence is diagnostic), point to `reaction_mode_source` when n_imag ≥ 2, and adjust the cluster boundary with `extract` instead of trimming by hand.

### Fixed

- Load results in the Colab GUI shows the viewer again; after an example was loaded it reported a changed input order instead. The energy plots follow the light or dark theme.

## [0.9.0] — 2026-12-06

### Breaking changes

- UMA and ORB models are compiled by default in every command except `sp`. `--no-compile` turns this off; analytical Hessians stay uncompiled, and without a C++ compiler the default warns and continues uncompiled.
- The finite-difference Hessian evaluates the displacements in batches sized from GPU memory (from total memory under `--deterministic`). Results change only by rounding.
- A Hessian read with `--read-hess` only seeds the TS search (and the Dimer). The final saddle check uses a Hessian computed at the final geometry, so a minimum is no longer reported as a first-order saddle.
- The endpoint optimizations of `all` use the YAML `opt`, `lbfgs` and `rfo` settings, including `thresh`, following the usual root/downstream rules; an explicit `--thresh-post` that conflicts with a YAML threshold is an error.
- `--solvent-model cpcmx` is rejected for forces and Hessians, because CPCM-X gives energies only (use it with `trj2fig`); before, the forces came from a different solvent model.
- Configuration YAML with duplicate keys, or whose root is not a mapping, is rejected; unknown `calc.precision` values are rejected.
- `--deterministic` with multi-worker UMA prediction is rejected.
- `extract` refuses to write over its input, center or selected-residue files, and `--ref-pdb` must list the same elements and, for PDB or mmCIF, the same atom names in the same order.

### Added

- `tsopt`, `opt` and `all` accept `--hess-device` for Hessian storage and matrix operations without changing the calculator device, as `irc` and `freq` already did. `all` forwards it to TS optimization, IRC, the frequency calculations and RFO endpoint optimization.
- `examples/calc_file/g16_calc.py` and `orca_calc.py` run Gaussian 16 and ORCA through `--calc-file`; settings come from environment variables, so the files work without editing.
- When the optimized IRC reactant or product does not have the bonds of the corresponding MEP endpoint, `all` writes a warning with the differing bonds to `run.log` and `summary.log` and records them under `endpoint_opt.connectivity` in `summary.json`; the status and exit code do not change.

### Changed

- Vibrational analysis keeps the PHVA eigenvectors in active coordinates and expands only the modes that are written; TS and minimum optimizations do the same.
- RS-I-RFO, RS-P-RFO and TRIM avoid a second diagonalisation and GPU-to-CPU copies in every step; restraint Hessians are added on the active block only; the IRC initial displacement back-transforms only the chosen mode; the EulerPC corrector computes the Hessian–displacement product once.
- GSM keeps only the latest perpendicular forces, skips the highest-image search when climbing is off, interpolates only the Cartesian components that change, and reuses the gradient at the Lanczos base point.
- AnySolv displaces only active atoms; PySCF energy-only requests skip the nuclear gradient.
- `scan3d` evaluates the interpolation in chunks and frees used start candidates; `--no-plot` skips figure-only work, and the combined IRC plot is drawn without a temporary XYZ file.
- Help, warnings and docs separate the optimizer's saddle check from the post-convergence frequency analysis of `--skip-final-freq`.

### Fixed

- Keep the autograd graph of the UMA analytical Hessian with fairchem-core 2.26, which returned an all-zero Hessian without an error. If the predictor still returns an energy without a graph, the run stops and suggests `--hessian-calc-mode FiniteDifference`. The default finite-difference Hessian was not affected.
- The ORB analytical Hessian stops with the same message when the energy has no autograd graph, instead of returning zeros.
- `all --thermo` keeps the imaginary-mode count from TS optimization instead of recounting rounded frequencies.
- The Dimer starting direction from a file is accepted when the rotation is biased; Dimer direction files are written only with `write_orientations: true`.
- QRRHO free energies stay finite for tiny positive frequencies, and `energy-diagram` rejects non-finite energies.
- `opt` no longer deletes an input that has the name of an output.
- GSM refinement no longer updates the original endpoints, so bond changes at the ends are detected; `path-search` keeps the segment report order after inserting a reactive segment; `scan2d` starts DLC runs from the chosen neighbour and uses the periodic dihedral distance to choose it; `scan3d` skips the volume plot when coordinates repeat; IRC options are type- and range-checked; optimizer trajectories end with the final geometry at the cycle limit, without duplicate frames between Dimer segments.
- Resume includes the calculator file's contents, works with an absolute `--tsopt-out-dir`, combines DFT diagrams only across segments with the same DFT settings, and writes its checkpoint before deleting outputs; the legacy `mep.pdb` is removed only after the output directory is locked; `all --dry-run` reports conflicting threshold settings; the log follows `all.out_dir` from YAML.
- MACE model paths and URLs keep their case; a failed SCF resets the DFT cache; xTB block Hessians with missing or repeated columns are rejected.
- `extract` reads Gaussian input with `Units=Bohr`, keeps modified-residue charges per call, and validates charges before writing.
- Colab uses a source checkout only for debug installs, caches examples per release, and no longer reuses a partly downloaded example.

## [0.8.0] — 2026-11-09

### Breaking changes

None.

### Added

- AnySolv energy and force corrections for MLIP calculations, including DMF; correction Hessians use finite differences of forces.
- Install with `pip install 'pdb2reaction[anysolv]'` and select `--solvent-model anysolv`. The bundled compact model is the default; MoE weights are configured explicitly.
- `--plot/--no-plot` on workflows that produce figures. Plots remain on by default; `--no-plot` retains numerical and structural outputs.
- AnySolv and MACE-POLAR citations in the existing method reference list.
- Updated English and Japanese setup and backend documentation.

## [0.7.1] — 2026-11-08

### Breaking changes

- Select the highest-energy internal local peak in each trajectory interval as the HEI, even when an endpoint has higher energy.
- Calculate MEP barriers relative to the preceding local minimum (basin), using the starting structure when no preceding minimum exists. Paths without an internal peak report a `null` barrier and do not proceed to TS optimization.

### Fixed

- Reduce interpolation overshoot in fully grown GSM strings with `--gsm-param energy` using centripetal Catmull–Rom interpolation.
- Respect an explicitly configured MACE `default_dtype` when `precision` is unset or `auto`.

### Added

- Suggest rerunning MEP searches with `--max-nodes 50` or higher when TS optimization ends with `n_imag=0`.
- Recommend `search.refine_mode: minima` with `--refine-path` and `--gsm-param energy`, and warn that combining these options with `peak` may cause endpoint optimization during refinement to fail.
- Report IRC endpoint optimization time separately.

## [0.7.0] — 2026-11-06

### Breaking changes

- Remove the `[orb]` extras due to conflict with `fairchem-core`. **The ORB backend itself is still available.** Install `orb-models` directly in a separate environment. If `fairchem-core` is already installed in that environment, uninstall it first.
- For atom pairs that include a metal, bond formation or cleavage now requires a larger change in interatomic distance. With the default `bond.metal_delta_fraction` of 0.40, the required change is about 1.0 Å for Mg–O. All bond detection, including the IRC endpoint matching of `all` and `irc`, reads the YAML `bond` section.
- Input alignment relaxations use the package L-BFGS defaults with the `gau` preset; the `--thresh` of `path-opt`, `path-search` and `all` no longer applies to them.
- If a segment stops before IRC, `all` continues with the remaining segments. If an MEP is available, the command exits with code 0, and `summary.json` reports `"execution_status": "completed"` and `"scientific_status": "partial"`; `pipeline_stop` keeps the first stop and `stopped_segments` lists every stop.
- When `all` runs without `--refine-path`, it skips segment creation and TS optimization for any interval whose highest-energy image is an endpoint, matching the behavior of `path-search` (`endpoint_hei`).

### Added

- `all --resume` continues after a process stop from the first unfinished segment, keeping the completed segments and their aggregate results.
- `all --precision-post tf32|fp32|fp64` sets the MLIP precision of TS optimization, IRC, the endpoint optimizations and freq; unset, they use `--precision`.
- `--compile/--no-compile` on every command that has `--precision` runs UMA or ORB through torch.compile; it pays off only in long runs.
- Python 3.13 is supported (`>=3.12,<3.14`); ORB still needs Python 3.12.
- A run that finds no compiler or CUDA build tools, or cannot start Chrome prints `Missing system prerequisite: ...` with the install commands instead of a traceback.
- Colab notebook: an `install_xtb` check box in Installation installs xTB.

### Changed

- UMA and ORB are no longer compiled by default, and UMA fp64 uses the fast-path settings (about 1.8x faster on a 632-atom cluster).
- `run.log` is written while the command runs, also records C libraries and child processes, and a rerun into the same `-o` appends to it.
- Without `-v 3`, FAIR-Chem's inference-settings line and choreographer's `Resorting to unclean kill browser.` are no longer shown.
- Colab notebook: the GUI fits the visible pane from 721 px wide. Clicking in the Mol* viewer now preserves the current view.
- ORB and MACE are installed after removing `fairchem-core`; MACE uses the latest `mace-torch`; MACE-POLAR-1 needs `pip install 'mace-torch[polar]>=0.3.17'`.
- Docs, skills and error messages use existing compilers; for a missing compiler or CUDA, they suggest loading gcc and CUDA with `module load` or installing `cuda-nvcc` with conda.
- Docs, skills and CLI help: wrong statements are corrected, unclear passages reworded, and ORB is installed in its own environment.
- For a TS with more than one imaginary mode, the hint suggests `--flatten` or a rerun in fp64 (`--precision-post fp64` for `all`, `--precision fp64` for `tsopt`, when the backend runs below fp64); `--refine-path` is suggested only when no imaginary mode is found.

### Fixed

- `all --resume-segment` continues a run that stopped during post-processing, and stops with an error when the post-processing precision differs from the saved run.
- Multi-segment `all` runs: the TS labels of the energy diagrams follow the segment numbers, the `summary.log` overview table covers every segment, and the MEP diagram is drawn for two or more intervals.
- `all`: a segment with an unconverged endpoint skips freq and DFT, keeps its last structures, and continues as `partial` with exit 0.
- `opt` and `tsopt`: final forces, steps and `convergence_thresholds` are recorded for every optimizer; forces match the final geometry.
- RS-P-RFO no longer stops when a step exceeds the trust radius only by rounding (at most 1e-9 relative).
- GPU DFT loads the environment's libcusolver on nodes without a system CUDA toolkit.

## [0.6.0] — 2026-10-24

### Breaking changes

- Require Python 3.12 (`>=3.12,<3.13`): Python 3.11 and 3.13 are no longer supported, and the `[orb]` extra installs orb-models >= 0.7.0, the release with orbmol-v2.
- The default UMA model is `uma-s-1p2p1` and the default ORB model is `orbmol-v2`, the models the backends recommend; `--backend-model uma-s-1p2` or `orb_v3_conservative_omol` selects the previous defaults.
- `--precision fp32` (and `calc.precision: float32` for ORB) is IEEE FP32 on every backend: ORB uses `float32-highest` instead of `float32-high` (TF32), and a TF32 run records `mlip_precision: tf32`.
- ORB models are compiled as orb-models does by default; `calc.compile_model: false` turns it off.

### Added

- Add `--precision tf32`: TF32 matrix multiplications for UMA (UMA Nitro where fairchem-core provides it) and ORB (`float32-high`), for screening; MACE, AIMNet2 and `--calc-file` reject it.
- Support the `uma-s-1p2p1-ft-d4rev` UMA fine-tune (ωB97M-D4rev; fairchem-core >= 2.24), the ORB `orbmol-v2` model (conservative, with learnable long-range electrostatics; orb-models >= 0.7.0), and `MACE-POLAR-1-S`/`-M`/`-L` (mace-torch 0.3.16 with graph-longrange 0.4.0); document the AIMNet2 `aimnet2-2025`, `aimnet2-nse` and `aimnet2-pd` models.

### Fixed

- UMA `fp32` no longer follows fairchem-core's default inference preset, which fairchem-core 2.24 made a TF32 mode; every UMA route passes explicit settings, and a predictor loaded in the other matmul mode stops the run.

## [0.5.0] — 2026-10-12

### Breaking changes

- The MCP server (`pdb2reaction-mcp` / `p2r-mcp`) and the `[mcp]` extra are removed; AI agents run the CLI directly with the bundled skills.
- Result JSON keeps `execution_status` and `scientific_status` and drops the generic `status` and duplicate reason fields (JSON schema 4.0); exit codes are 0 for success or a usable partial result, 1 for failure, 2 for invalid input, and 130 for interruption.
- `add-elem-info` and the `all` preflight keep element columns that already hold a valid symbol; `--overwrite-elem` re-infers every column.
- `--print-parsed` is removed from `scan`, `scan2d`, and `scan3d` (use `--dry-run`), `freq --coord-type` is removed, and YAML `rsirfo.root` and DFT solvent models other than lowercase `pcm`/`smd` are errors.

### Added

- Add a stateful PySCF/GPU4PySCF calculator backend to calculator-consuming workflows, with SCF reuse between steps, analytical Hessians, native PCM/SMD, and opt-in checkpoints.
- Add `--scf-stepwise-grid` to `dft`, `all --dft`, and `-b dft` (on by default; `--no-scf-stepwise-grid` turns it off): the first SCF converges on a coarse grid and passes its density to the SCF on the requested grid.
- Add distance, angle, and dihedral coordinates to `scan`, `scan2d`, `scan3d`, and `all`, and `all --resume-segment N` to restart post-processing from a saved MEP.
- Add `--read-hess` and `--dump-hess` to pass one plain NumPy `.npy` Hessian between `freq`, `tsopt`, and `irc`.
- Add `--skip-final-freq` to `tsopt` and `all`, `--hess-device` to `freq` and `irc`, and `--solvent-xtb-cmd`; warn about YAML sections that no command reads.

### Changed

- Reorganize the English and Japanese documentation for first-time users and merge the agent skills into seven.
- Use the low-memory direct-JK GPU route for closed-shell DFT, the current FAIR-Chem/Torch stack, and native CUDA 13 DFT wheels; retain CUDA 12 through the `dft-cuda12` extra.
- Classify imaginary modes with the strict ν < −5.00 cm⁻¹ criterion, use TS-BFGS updates for RFO minimizations, and run terminal PHVA in `tsopt` and continue `--flatten` after an energy-plateau stop.
- Use common CLI names with compatibility aliases and `--flag/--no-flag` toggles, reject conflicting explicit CLI and YAML values, and name the MEP trajectory `mep_trj.pdb`.
- Refuse an `all` output directory that another run is using, and do not let `path-search` or `add-elem-info` (without `--overwrite`) replace an input file.

### Fixed

- Read an `-s` stage literal longer than the operating-system path limit as a literal instead of stopping with `File name too long`.
- Cut amino-acid centers in `extract` at the model boundary like other residues and read Amber terminal names such as `NPRO` as the standard residue (an N-terminal proline counts +1); `all` stops when a cut has no cap hydrogen.
- Infer PDB elements correctly for LEaP chlorine and bromine names (` CL1`), four-character ligand hydrogens (`HG11`), blank element columns, and dummy-atom names (` X1 `), and stop reading PDB files with ASE, which made a blank-column `CA` calcium in the charge and multiplicity check.
- Apply the nested YAML sections `opt.lbfgs`, `opt.rfo`, `stopt.lbfgs`, `stopt.rfo`, and `freq.thermo`, which were ignored or made the run fail.
- Finalize `all` summaries after a non-converged TS optimization and stop before IRC, and pass the Hessian of the kept `tsopt --flatten` result to `--dump-hess` and IRC.
- Keep the atom order of PDB inputs without alternate locations when a residue's atoms are not contiguous; writing the output PDB failed.
- Keep RS-P-RFO TS optimizations going when a second negative mode couples only weakly to the gradient; the restricted-step update of alpha could turn negative or stall and stop the run.
- Extract from every input in `all --dry-run`, so the checked model is the union model of the real run; it used the first input only.
- In the Colab notebook, reset the Mol* view when a structure with another atom count is loaded (an example loaded after another showed an empty viewer; switching between Reactant and Product keeps the view), and install orb-models 0.7 on Python 3.13 runtimes (pip fell back to 0.5, so ORB runs stopped with a backend error).

## [0.4.16] — 2026-09-19

### Changed

- Report execution and scientific status separately; classify a valid TS1 with one unsuccessful endpoint and a converged higher-order saddle point as `partial`.
- Use wB97M-V/def2-SVP as the default DFT method.

### Fixed

- Preserve peptide continuity for amino-acid extraction centers and warn about non-C–C covalent model boundaries.
- Stream XYZ trajectories during PDB/CIF conversion to reduce peak memory.
- Align the English and Japanese guides and update installation and release links.

## [0.4.15] — 2026-09-16

Replaces the withdrawn v0.4.14 release.

### Breaking changes

- JSON schema 3.0 removes IRC directional success fields and the `energy_reactant_hartree` / `energy_product_hartree` aliases; diagnostics are reported separately from numerical convergence.

### Changed

- Replace the 5 cm⁻¹ cutoff with the pysis imaginary-mode criterion; retain signed frequencies and soft positive modes.
- Set the DMF iteration cap to 3000; `--max-depth` now counts subdivision levels (`0`: no subdivision).

### Fixed

- Correct RFO/Hessian updates, TS mode mapping and frequency caches.
- Fix UMA initialization and analytical Hessians ([#298](https://github.com/t-0hmura/pdb2reaction/pull/298)).
- Fix `all --dft`, scan/endpoint status handling and plot export.
- Fix ORB installation with Python 3.12 Colab runtimes, result previews and scan display.

## [0.4.14] — 2026-09-16

> Withdrawn due to extra Hessian evaluations and optimizer changes. Use [v0.4.15](https://github.com/t-0hmura/pdb2reaction/releases/tag/v0.4.15) instead.

## [0.4.13] — 2026-09-02

### Added

- Add compact COMT methyl-transfer examples for the Colab Endpoint and
  Scan-lists modes.

### Changed

- Improve the Colab workflow guidance, built-in example walkthroughs, and
  linked setup and runtime help.

### Fixed

- Route the first Colab `Load results` action through the native browser bridge.
- Default the Colab generated-file preview to `summary.log` at the output root.

## [0.4.12] — 2026-08-29

> Upgrade warning: unchanged inputs can produce different geometries, energies/barriers,
> vibrational classifications, thermochemistry, and scientific/terminal status. Users of
> `result.json`/`summary.json` must review the Breaking changes and output-schema updates below.

### Breaking changes

- **JSON schema 2.0 (breaking).** `post_segments[].uma` became `.mlip`, `gibbs_uma` became
  `gibbs_mlip`, and `gibbs_dft_uma` became `gibbs_dft_mlip`; the old keys were removed. This is
  `schema_version: "2.0"`. Update parsers before upgrading.
- **MCP `search_paths` now requires `product_pdb` (keyword-only).** It previously took
  `search_paths(input_pdb, charge=None, *, …)` and sent only the input endpoint; it now requires
  `product_pdb: str` and sends both endpoints. Existing calls that omit the product fail with
  `TypeError`. Migration: pass `product_pdb=<product structure>`.
- Remove the public `--tr-projection` option and the `legacy-active` treatment.
  Frozen-boundary PHVA now always uses the constrained treatment; stale YAML
  values fail explicitly.
- Rename the `path-opt` / `path-search` string-optimizer preset flag
  `--thresh-stopt` to `--thresh-gsm`. The former spelling is no longer accepted.
- **Split the MEP cycle budget per algorithm.** `all`, `path-opt`, and
  `path-search` replace `--max-cycles` with `--max-cycles-gsm` (GSM
  string-optimizer cycles, which also bound the fully-grown string) and
  `--max-cycles-dmf` (DMF IPOPT iterations). One flag previously wrote both
  engines' budgets even though they count different things, mirroring the
  `--thresh-gsm` / `--thresh-dmf` split. `opt`, `tsopt`, `scan`, and `irc` keep
  their own `--max-cycles`.
- **The energy-plateau stop is now opt-in and off by default**
  (`opt.energy_plateau: false`). A flat energy is not evidence of a stationary
  point, so a run that stopped there reported `stalled` while leaving the
  geometry unconverged, and a TS search stopped that way typically still
  carried extra imaginary modes. `--max-cycles` remains the real bound on every
  run. Turn the stop back on with `--stop-plateau` (see Added); YAML
  `opt.energy_plateau: true` also still enables it.

### Added

- Add `--gsm-param {equi,energy}` to `all`, `path-opt`, and `path-search` as an advanced GSM node-parameterization control; `equi` remains the default.
- Add advanced `--write-ref-merge` control for optional `mep_w_ref` / `hei_w_ref` coordinate composites.
- Add `--stop-plateau/--no-stop-plateau`, `--stop-plateau-thresh`, and
  `--stop-plateau-window` to `opt`, `tsopt`, and `all`, exposing the
  energy-plateau stop and its two tuning values on the command line.
- Add `--thresh-gsm` and `--thresh-dmf` to `all`, `path-opt`, and
  `path-search`, separating endpoint, GSM, and DMF convergence controls.
- Add `all --tsopt-from-mep-tan/--no-tsopt-from-mep-tan` for benchmarkable control
  of the default-on HEI tangent handoff to Hessian TS optimization.
- Report citations for the methods actually used at the end of `summary.log`
  and final stdout, and expose the same `{method, citation, doi}` records as
  `summary.json.references`.
- Cancel a running Colab job from the interface, and send an occupied output
  directory to `result(1)`, `result(2)`, … instead of writing into it.
- Add an mmCIF/large-PDB bridge (atom-identity–preserving; multi-model input keeps the first model,
  with a warning), exact chain/residue/atom selectors, safe duplicate atom-name handling, and CIF
  output companions with original IDs.
- Add a release-pinned, keyboard-accessible Colab GUI for ordered structure input,
  workflow-aware command construction, interrupt-safe execution, and current-run-scoped
  result inspection/downloads. Its compact Input, Viewer, Options, and Results
  workspace co-locates workflow selection with a 4:3 molecular view. Exact 3D
  picks use Mol*'s native focus and selection behavior without rebuilding the
  viewer. The GUI keeps primary-input selections separate from view-only secondary
  structures and rolls back failed structure switches. Center selectors retain chain and insertion-code
  identity; incompatible secondary views suppress primary selection and measurement overlays.
  Validation follows the exact command and content hashes for every
  existing-file input declared by the selected Click command, while its transcript remains
  separate from current-run diagnostics. Private runtime files avoid upload collisions;
  Results links one trajectory control to the 3D frame and energy-profile cursor, while
  keeping static diagrams, SVG, HTML, CSV, PDF, and other generated files in a separate
  preview; missing energies, failures, cancellations, and diagnostic bundles remain explicit.
  The input queue appends uploads as removable rows, keeps water visible on request,
  and derives searchable per-option controls and click-to-open help from the selected
  live CLI. Key and advanced controls remain collapsed until needed, while the
  generated command line stays visible.
  Results can preview bounded PDB, CIF/mmCIF, and single-structure XYZ artifacts.
- Add opt-in IRC `--never-stop` / `all --irc-never-stop`; it bypasses physical
  gradient and energy stops and traces to the cycle cap.
- Add `tsopt --ref-mode PATH` to seed TS mode-following with a reference mode;
  `all` auto-supplies the MEP tangent at the HEI image.
- Add `all --irc-step-size`, forwarded to the IRC child as `--step-size`.
- Add `all --freeze-atoms`, the CLI spelling of `geom.freeze_atoms` that every
  single-stage subcommand already accepted. The list is merged with
  `--freeze-links` and reaches every child stage.
- Add `opt`/`all --reject-uphill/--no-reject-uphill` (default off); on `all`
  it applies to post-IRC endpoint re-optimization only.
- Detect the molecular point group and external rotational symmetry number for
  every `freq` structure and include the rotational `1/sigma` correction
  automatically. `thermo.symmetry_number` remains an advanced YAML override.

### Changed

- Remove the redundant `Path with N moving images.` startup line; tagged GSM sections and `String=...` records identify progress.
- Publish each refined segment MEP as `segments/seg_NN/mep_trj.xyz` and restore aggregate/per-segment trajectories in Colab Results.
- Enable repeated trajectory playback by default and place the trajectory/energy view before result status and generated-file details in Colab.
- Show Hessian cache-reuse notices at `-v 2`; cache identity and rejection details remain at `-v 3`.
- Use finite cycle defaults of 100000 for ordinary optimization and TS/endpoint
  optimization, 300 for GSM/DMF, and 125 for IRC. An explicit YAML `null`
  remains the uncapped engine value.
- Report every option's effective default. Options whose real default lives in
  a config block are declared `None` so an explicit value stays distinguishable
  from an omission; each now carries that default as a display string, so
  `--help`, `--help-advanced`, the generated reference and the Colab Options
  pane stop reading as unset. The Colab controls -- dropdowns included -- label
  and select `default: <value>`, or `default: None` when there genuinely is none.
- Drop the notice that replaced the preparation panel for workflows that
  extract internally; the panel is simply hidden.
- Name the custom-calculator entry point `--calc-file-func-name`. It names a
  callable inside `--calc-file`, which the previous spelling `--calc-factory`
  left unsaid. `--calc-factory` is removed rather than aliased.
- Head the stdout citation block `====== Citations & References ======` like
  every other console section. `summary.log` keeps its numbered
  `[6] Methods and citations`; the two share one renderer, so the log file's
  section index was leaking into the console. Each method and its numbered
  reference are now printed on separate lines.
- Reconcile a completed Colab run from the browser heartbeat when its final
  widget update is lost, restoring the controls and Results without rerunning
  the GUI cell.
- Keep one execution path in the Colab GUI. An unreachable async twin of the
  whole run path (`_start_async_task`, `_do_validate_async`, `_do_run_guarded`,
  `_do_run_async`, `_stream_async`, `_stop_async_process`,
  `_validate_command_async`, `_async_task_done`) was never called, so a reader
  had two implementations to reason about and only one ever ran. Removed with
  three unreferenced one-liners; the notebook cell is 261 lines shorter.
- Correct the `baker` description in the `opt` skill page: convergence requires
  all four force/step thresholds AND the energy change, not the published
  force-and-either form. The contract gate pinned the stale sentence.
- Rename the Colab preparation button to "Extract cluster & use it", and put a
  one-line hint where the panel used to vanish: `all` extracts internally and
  `extract` is itself the extraction command, so the panel is hidden for both
  and the hint names the route to a standalone cluster.
- Keep the RS-P-RFO minimization- and maximization-subspace line searches off by
  default, matching the bundled engine, while honoring explicit
  `rsirfo.min_line_search` / `rsirfo.max_line_search` YAML values. RS-I-RFO and
  TRIM do not consume these RS-P-RFO line-search controls.
- Limit Hessian-family TS workflows to one `rsirfo.roots` entry and keep
  ordinary-RFO `rfo_overlaps` state tracking out of effective TS optimizer
  kwargs, matching the v0.4.11 TS configuration boundary.
- Run exact PHVA after the actual proposed TS step satisfies every configured
  convergence criterion, or after an opt-in energy-plateau stop. Gaussian-family
  presets no longer accept a verified saddle from force convergence alone;
  exact saddle order is the final additional test after normal convergence,
  and a zero-step higher-order saddle exits cleanly for flattening instead of
  raising a step-length error.
- Skip workflow-level PHVA and imaginary-mode export when a Hessian-family TS
  run stops for any reason other than convergence or an energy plateau, including
  `max_cycles` exhaustion. Both imaginary-mode JSON fields are then `null`.
  Plateau exits run PHVA but retain `stalled`; other exits are `not_converged`.
- Require an explicit `--modified-residue NAME:charge` for built-in residue
  names whose protonation state does not imply one nominal charge. The same
  option can override an existing dictionary charge for one extraction, after
  which the built-in mapping is restored.
- Estimate molecular volume from the union of complete van der Waals spheres,
  using a radii-aware sampling box so overlaps are not counted twice and outer
  sphere regions are not clipped. Label the unchanged molar-volume conversion
  correctly as cm³/mol.
- Stop forcing one reparametrization pass per growing-string cycle. An image
  already inside the parametrization tolerance is no longer displaced, and
  coincident parameter densities are rejected instead of divided.
- Make `sp --hess` use the shared `FiniteDifference` default for every MLIP
  backend; select `Analytical` explicitly when desired.
- Give an explicit `all -q/--charge` highest priority over extracted or
  workflow-derived charge. A mismatch is reported as a warning; omitting `-q`
  retains automatic derivation.
- Make uphill-trial rejection opt-in for minimum optimization. When enabled,
  its tolerance is `1e-4` Hartree; TS optimization always leaves it disabled.
- Restore ordinary IRC's pre-v0.4.12 energy-rise stop: any positive one-step
  rise stops that direction. `--irc-never-stop` bypasses this and the other
  physical endpoint criteria until the cycle cap.
- Derive the system charge in the Colab notebook from `--ligand-charge` when it
  is available, omitting `-q`; a ticked charge box is now an explicit override.
- Offer the scientific workflows in the Colab workflow selector. The utility
  subcommands remain available from the command editor.
- Install the DFT extra by default in the Colab notebook and verify PNG export
  by rendering one. A first run takes several minutes.
- Label thermochemistry as `E + G_corr = G`, force uphill rejection off for
  transition-state optimization, and keep its toggle limited to minimum and
  post-IRC endpoint optimization.
- Apply the `baker` preset as a deliberately tightened variant of the published
  criterion (Bakken and Helgaker, J. Chem. Phys. 117, 9160 (2002)): maximum
  force, RMS force, maximum step, RMS step and the energy change must all hold,
  including the final check of a retained lower-energy geometry at the
  uphill-rejection trust floor. A zero-length step settles the energy criterion,
  because the geometry cannot move.
- Remove the unused 74-field `AllContext` scaffold and its mirror-count test.
- Pin backend setup recipes to the official PyTorch 2.8 wheel matrix and keep
  optional CUDA toolkit/compiler modules out of prebuilt-wheel HPC jobs.
- Derive the existing `path-opt --max-nodes 20` default from shared
  configuration; GSM/DMF count movable images, excluding the two endpoints.
- Project only rigid modes that are an actual null space of the frozen system for
  PHVA, IRC, Dimer, and TS validation, and record the effective mode. The former
  active-fragment projection could hide a real imaginary mode, so `n_imag`, ZPE
  and ΔG‡ move on frozen-boundary systems. The superseded
  `--tr-projection legacy-active` treatment and its public option are removed.
- Keep the default Hessian TS search on standard restricted-step root
  following. Trial mode-loss rejection, intermediate eigenvalue-structure
  gating, automatic saddle recovery, and automatic displaced multistarts are
  disabled by default. Exact PHVA remains the terminal authority and requires
  `n_imag = 1`; explicit `--flatten` remains available for extra modes.
- Record backend, model, and canonical effective precision in calculator-backed
  leaf and aggregate JSON outputs.
- Break the product import cycle by relocating shared charge/residue services and
  lowering the normal-mode kernel into the bundled engine; no CLI, numerical, or
  JSON change.
- Keep finite-difference Hessian assembly, low-rank Bofill updates, and mass
  scaling device-resident on GPU runs, avoiding per-step host round-trips.
- Make periodic IRC HDF5 trajectory checkpointing opt-in
  (`irc.dump_every: null` by default). Enabled checkpoints contain coordinates,
  energies, and gradients, but never a dense Hessian.
- Seed TS optimization from the MEP tangent: `all` writes the HEI tangent and
  passes it to the TSOPT child as `--ref-mode` by default. With
  `--no-tsopt-from-mep-tan`, TSOPT selects from the initial-structure Hessian modes.
- Skip the BFGS Hessian update when the curvature `s·y ≤ 0` (previously logged and
  applied); this changes the Hessian, step, and geometry for BFGS runs that hit
  non-positive curvature.
- Decide IRC endpoint minimality on an exact endpoint Hessian (active-space
  projected) under the opt-in `--irc-pos-def`, replacing the integrator's
  quasi-Newton Hessian; the endpoint can converge at a different geometry.
- Select one `fix-altloc` label per residue by mean occupancy (was per-atom
  highest-occupancy); a different conformer can be written, moving downstream
  geometry and energy.
- Seed `scan2d`/`scan3d` grid points only from explicitly converged relaxations,
  and reference relative and minimum energies to the seed-eligible points only, so
  every `energy_kcal`/`min_energy_hartree` shifts when any grid point fails.
- Isolate Direct-Max-Flux configuration per invocation (`fresh_dmf_config`
  deep-copy); repeated in-process/MCP path-optimization runs no longer share
  mutated nested defaults.
- Bump the MCP subcommand-result envelope `schema_version` from `1.0` to `1.1`
  (`MCP_SUBCMD_RESULT_SCHEMA_VERSION`). Clients that pin the contract on this
  constant must update their expected value.
- `result.json`/`summary.json` gained additive, producer-dependent field families — a `run_id` (from
  `PDB2REACTION_RUN_ID`; a conflicting id is rejected); `execution_status` and
  `scientific_status` with reasons and expected/observed item ids; per-stage or
  per-point outcomes where the producing mode evaluates those leaves; per-segment
  `converged`, `irc`, and `endpoint_opt` records;
  `endpoint_assignment` provenance; `current_output_paths`; and resolved
  calculator/precision provenance. These are additive for consumers that tolerate
  unknown fields; strict schemas, exhaustive decoders, and snapshot diffs may still
  need updating. `scientific_status` also participates in usability/promotion
  decisions, not only provenance. Aggregate success requires every applicable
  producer convergence signal; direct-TS segments do not invent an MEP gate.
- `key_output_files` now lists only the artifacts claimed by the current
  invocation's run manifest rather than files discovered under the output tree, so a
  reused `-o/--out-dir` no longer reports stale files from an earlier run.
- Frequency JSON/YAML records `symmetry_number` and
  `symmetry_number_source`; `all` copies complete child provenance into each
  post-segment's `thermo_symmetry` map for R/TS/P.
- Write `result.json`/`summary.json` by staged atomic replace (fsync + `os.replace`,
  mirror first) and raise on a write failure that was previously swallowed;
  XYZ→PDB/CIF conversion builds the whole output in memory and validates every frame
  (atom count, element order, shape, finiteness, PDB column width) before writing,
  raising where v0.4.11 warned-and-skipped or emitted a corrupt record. Valid-input
  output bytes are unchanged.

### Fixed

- Derive aggregate TS imaginary-mode status from the terminal exact-PHVA TSOPT
  record, so a validated first-order saddle is not reported as missing
  validation when the legacy presentation block is absent.
- Keep Hosted Colab cluster preparation in its shared loading state until the
  extracted model is selected and Mol* displays it.
- Restore the intended Mol* expanded-view defaults, clear the manual-command
  notice on Rebuild, and keep combined-IRC endpoint labels below their markers.
- Initialize generated Colab numeric controls from each option's effective CLI
  default instead of its Click range minimum, and omit the flag again when the
  control is restored to that default.
- Keep energy-weighted GSM parametrization finite across minimum-energy and flat intervals while rejecting invalid energies.
- Anchor multi-step MEP diagram Hartree values to the complete path endpoints.
- Disable `mep_w_ref` / `hei_w_ref` output by default and restrict explicit
  generation to aligned `path-search` runs.
- Bound Plotly/Kaleido static-image export to ten minutes in an isolated
  renderer process so a stalled Chrome startup or shutdown cannot block a
  scientific workflow indefinitely.
- Disable polynomial line search inside the Hessian Guided Dimer and reject
  attempts to enable it, because the effective Dimer force is not conjugate to
  the reported physical energy.
- Keep IRC branches diagnostic when energy-based displacement cannot find a
  downhill departure; later small-gradient termination can no longer certify
  or cache such a branch.
- Correct modified-residue and charge-precedence guidance: built-in charged
  residues must not be re-registered by a bare zero-charge name, and explicit
  ligand-charge derivation outranks YAML `calc.charge`.
- Separate the Colab workspace-path and example actions, restore `opt --dump`
  trajectories from the `[command]` entry in `run.log`, and persist `run.log`
  for ordinary output-directory CLI runs.
- Number TS candidates, validated TS structures, and intermediates across linked
  Colab MEP/IRC trajectories, and label combined IRC endpoints by direction.
- Map `all --freeze-atoms` and YAML `geom.freeze_atoms` from original full-input
  indices to extracted active-site model indices before every child stage.
- Label the Colab advanced-control disclosure as `Show All options`.
- Load an existing Colab-workspace file through the validated input queue and
  restore `./result_all/` whenever a built-in example is loaded.
- Show workflow warnings from `scientific_status_reasons` above Colab result tables while
  keeping Run details limited to execution metadata.
- Keep the complete MEP summary visible at default pipeline verbosity,
  including no-change results and every segment's barrier and reaction energy.
- Reconcile reported frequency modes against active DOF, rigid modes, and the
  near-zero window; render reproduced commands shell-safely and keep the
  pre-postprocessing core-MEP completion wording scientifically neutral.
- Give generated text and log previews a bounded, visible scroll region in the
  Colab Results panel.
- Report `all` summary modes as `MEP` / `Scan` / `TS-only` and show absolute
  root and internal path-module output directories in `summary.log`.
- Match the interactive Colab energy-level segment and connector proportions
  to the CLI diagram and shrink overlong level annotations to fit their bars.
- Keep the scan2d/scan3d starting reference as the `-1` row in `surface.csv`
  while excluding it from energy baselines, interpolation, and plots.
- Raise the scan2d colored base surface 0.005 kcal/mol above the scene floor,
  keeping explicit contour lines at +0.01 kcal/mol to avoid WebGL z-fighting.
- Compact the Colab run/output and Results status surfaces and enlarge
  scan-grid pick markers while retaining the scan3d color scale.
- Activate the Colab Results tab before rendering completed results, keep
  energy/MEP/IRC and imaginary-frequency selectors reusable, and reserve plot
  space for MEP/IRC labels.
- Keep Hosted Colab result selectors active after DOM replacement, label TS and
  IRC endpoints without overlap, select `summary.log` in generated files, and
  use pause semantics for trajectory playback.
- Report the exact MLIP model and UMA task in logs, JSON, and Colab Results, and
  include model-specific UMA, Orb-v3, MACE, and OMol25 citations.
- Keep cancelled Colab runs on the active tab and out of completed-result views.
- Restore the reviewed Colab selection UI: persistent removable chips, concise
  workflow labels and center summaries, explicit frozen-atom completion, and a
  compact staged-scan editor; small-molecule freeze picking now starts only on
  `Pick frozen atoms`.
- Fail closed on unknown execution and missing per-segment post-processing, validate TS imaginary modes without requiring thermochemistry, and clear stale scientific-status reasons.
- Preserve internal result identity while presenting aggregate structure-linked MEP/IRC profiles, reset prior result state before reload, and recover only declared or current-run artifacts.
- Preserve the TSOPT stop cause in aggregate warnings and apply the resolved frequency zero cutoff when `summary.log` counts imaginary modes.
- Keep optimizer verbosity monotonic and show Hessian cache reuse at `-v 2` without exposing raw DFT child diagnostics below `-v 3`.
- Translate internal partial-result codes into concise, actionable warnings in `summary.log` and final stdout.
- Preserve the blank line before the first MLIP model-load announcement even when an stderr warning immediately precedes it.
- Record terminal PHVA as `skipped`, rather than `unavailable`, when a non-converged Hessian TS optimizer does not authorize the analysis.
- Bound the complete minimum-RFO line-search/GDIIS displacement by scaling it
  to the trust radius while preserving its accelerated direction.
- Enforce the same trust radius on hard-case Newton and reference RFO steps,
  preventing near-degenerate solvers from returning oversized displacements.
- Keep an explicit finite cycle cap when resuming a checkpoint written by an
  uncapped optimizer.
- Retain endpoint-optimization diagnostics when `--dump` is enabled.
- Remove the unreachable workflow-level path-mode multistart recovery block;
  non-converged TS runs retain their geometry and skip PHVA/recovery.
- Ignore final exact-PHVA negative frequencies smaller than the configured
  saddle-imaginary magnitude threshold when certifying saddle order, matching
  the existing imaginary-mode display, export, recovery, and flattening policy.
- Gate MEP `--ref-mode` handoff to Hessian TS optimizers; Dimer records the handoff as not applicable instead of receiving an option it rejects.
- Preserve a non-converged or stalled TS final structure and stop before terminal PHVA.
- Use the configurable `freq.zero_cutoff_cm` value for standalone frequency analysis, flattening, and TS saddle classification.
- Restrict reference-aligned reaction-mode selection to negative exact-PHVA modes and validate the selected frequency before IRC. Invalid or missing selections use an explicit lowest-imaginary root-0 fallback with unverified reaction identity.
- Separate numerical optimization status from saddle order. A converged higher-order stationary point is not a first-order TS, but `all` may perform warning-labelled diagnostic IRC when a valid negative root exists.
- Synchronize EN/JA docs, skills, live help, generated command references, and checked-in contract tests with the current behavior.
- Remove the replaced path-tangent helper and one unreferenced mass-weighted-frequency wrapper; larger workflow and Notebook refactors remain deferred.
- Remove residual internal acceptance of the retired `light` and `heavy` optimizer aliases.
- Keep the start-up artwork out of a dry run. `--dry-run` now prints only
  the `pdb2reaction ver. <version>` line, so a planning run reads as a plan;
  a real run is unchanged.
- Log the endpoint-alignment snap. The per-step line reports the gap measured
  before the anchors are set onto the reference, so the final step now also
  states the achieved coincidence and that the anchors stay frozen through the
  finishing relaxation.
- Rebudget endpoint alignment. Its finishing relaxation — the only one whose
  convergence decides whether a pair is reported as aligned — now gets
  `OPT_BASE_KW["max_cycles"]` (10000) instead of 1000, while each intermediate
  relaxation keeps 1000 because its result is never read. The scan-step guard
  drops from 10000 to 100 steps, so it bounds anchor travel at 10 Å instead of
  1000 Å. All three entry points now state the same defaults; the pair-level one
  previously read 50/200/1000 even though the sequence the workflows call always
  overrode it.
- Classify the Colab flag panel from the live command definition: options hidden
  from `--help` are listed under Advanced flags and the rest under Key flags, so
  the panel covers every flag of the selected command.
- Announce a model-weight download only when the weights are not already cached.
- Offer each transition state's imaginary mode in the `all` and `tsopt` Results
  view, labelled by segment and wavenumber, and animate it as a vibrational mode
  instead of falling back to the reaction path.
- Drive Mol* reverse synchronization from a real user action on its model
  controls instead of polling the rendered label, so scrubbing the reaction path
  no longer competes with the viewer's own frame updates.
- Keep Hessian status and timing lines adjacent to the surrounding optimizer
  cycle rows instead of inserting blank lines before and after each Hessian
  evaluation.
- Report only the calc settings a caller actually chose. Every workflow seeds
  `calc_cfg` from the UMA-flavoured default block, so a key UMA accepts and the
  selected backend does not is an untouched default, not a choice: ORB, MACE and
  AIMNet2 runs printed seven or eight such settings every time, which buries the
  line it belongs to. A key outside UMA's own accepted set is genuinely unusable
  and is still reported.
- Stop relaying orb-models' two notices about the precision the ORB backend
  selects on purpose ("Setting global torch default dtype" and "Consider
  passing 'precision=float32-high'"). Float64 is deliberate: TF32 matmul force
  noise inflates finite-difference Hessians into spurious imaginary modes.
  Every other orb-models warning still reaches the log.
- Forward `all --thresh` to the staged scan stage.
- Honor a YAML-pinned `dmf.ipopt_options.dual_inf_tol`.
- Apply the `baker` preset as a deliberately tightened variant of the published
  criterion (Bakken and Helgaker, J. Chem. Phys. 117, 9160 (2002)): maximum
  force, RMS force, maximum step, RMS step and the energy change must all hold,
  on every evaluable cycle including the first retained geometry. The published
  maximum-gradient AND (energy-change OR step) form accepts geometries whose
  remaining RMS force still displaces the structure. A zero-length step settles
  the energy criterion, because the geometry cannot move.
- Convert Cartesian coordinates from Bohr to Angstrom before the
  thermochemistry hand-off; the moments of inertia, rotational entropy and
  absolute Gibbs energies were computed from Bohr values in an Angstrom contract.
- Require every internal-coordinate component to satisfy the back-transformation
  tolerance before the iteration is accepted; a single converged component used
  to end it.
- Apply the thermochemistry policy's `zpe_scale` (passed on as
  `zpe_scale_factor`) exactly once to the reported zero-point energy and to the
  vibrational internal energy. Values other than the default `1.0` were scaled
  twice.
- Collect invalid primitive indices from the actual dihedral and bend index
  lists instead of assuming contiguous ranges, keeping both sets.
- Correct the diagnostic QRRHO free-rotor partition function (frequency instead
  of wavenumber, plus the missing factor of pi); reported QRRHO entropy and Gibbs
  energy come from the Grimme interpolation and are unchanged.
- Evaluate the vibrational heat capacity through a series expansion for small
  exponents and `expm1` elsewhere, removing the cancellation error near zero.
- Resolve legacy MACE-OFF23 size aliases to their upstream model sizes.
- Keep the IRC running when the EulerPC corrector oscillates. The corrector
  descends the two-point interpolated surface rather than the real potential,
  so a reversal there is an interpolation artifact; it now warns and keeps the
  last non-oscillating point instead of aborting the whole run.
- Stop `scan2d` after writing `surface.csv` with a clear diagnostic when fewer
  than three non-collinear converged grid points remain, instead of passing an
  underdetermined data set to SciPy's RBF interpolator.
- Read the bundled pysisyphus optimizer's legacy comma-delimited Hartree XYZ comments in
  `trj2fig` and other strict trajectory consumers without treating unrelated
  numeric comments as energies.
- Reject unknown options and orphan arguments in commands that retain historical
  grouped `-i`/`-s` syntax, including in-process Click invocations, instead of
  silently treating residual tokens as compatibility values. Reject
  `all --scan-lists` with multiple inputs instead of silently selecting the
  endpoint-path route and ignoring the staged scan.
- Preserve YAML values for workers, workers-per-node, and the DMF backend unless
  the corresponding `all` option is explicit; forward explicit values, including
  `1`, to scan and path child commands.
- Keep Hessian-Dimer orientations and off-center images on the frozen Cartesian
  constraint manifold, refreshing constraint-compatible rigid null modes at
  each central image.
- Resolve the `sp --hess` frozen active-block contract before calculator
  construction so `--show-config`/`--dry-run` and runtime configuration agree.
- Make ORB analytical Hessians robust to double-backward saved-tensor mutation,
  and atomically roll back rejected RFO/L-BFGS trials and optimizer state.
- Keep interpolated/GDIIS RFO displacements on the reference step's tensor
  device, preventing a CUDA-to-NumPy conversion failure during Hessian scans.
- Reject `n_imag=0` TS minima using exact Cartesian PHVA or internal-coordinate
  optimizer-space order; restore lost path curvature and flatten only extra modes.
- Make TS/frequency/IRC/endpoint Hessian reuse coordinate- and direction-safe,
  and gate `all` continuation on numerical convergence, completed terminal PHVA, and a valid negative IRC root. Higher-order results remain uncertified but may continue through warning-labelled diagnostic IRC.
- Preserve CLI-over-YAML precedence for charge/spin, flatten, custom calculator
  factory, and scan configuration across standalone and `all` workflows.
- Leave calculator/solvent provenance null when `scan3d --csv` redraws external
  data, and honor EulerPC's normalized IRC filename prefix in conversion/JSON.
- Apply the ZPE scale factor exactly once in thermochemistry, so a non-unity
  factor no longer enters the reported ZPE and `U`/`H`/`G` quadratically.
- Isolate each Dimer's random state from the process-global NumPy RNG, and raise
  a clear error for an invalid rotation method.
- Run the `opt --flatten` loop when the optimizer stalls on an energy plateau.
  The loop rebuilds the Hessian and displaces along the remaining imaginary
  modes, so a stall is exactly when it is wanted; only a flatten *retry* that
  stalls again stops the loop.
- Keep optimizing when `opt.dump_restart` is set on an optimizer class whose
  restart state is not declared: the unsupported checkpoint is refused once,
  further dumping is disabled, and the run continues instead of aborting.
- Resolve the rigid-mode default from one place, so the `freq`/IRC/TS-optimizer
  fallbacks can no longer drift apart from the documented default.
- Convert `sp`'s YAML `geom.freeze_atoms` from 1-based to 0-based like every other
  command; `sp` previously froze the atom one index too low.
- Zero frozen-atom entries of the xTB-solvent and harmonic-restraint force and
  Hessian deltas, restoring the frozen-atom invariant the base calculator enforces;
  `HarmonicBiasCalculator` now defines `get_hessian` (restraint runs previously used
  the unbiased base Hessian). Forces, convergence, and frequencies change when a
  frozen atom lies in the partial-Hessian block or a restrained pair references one.
- Return no thermochemistry from the `all` frequency stage on a nonzero exit instead
  of parsing a stale `thermoanalysis.yaml`, so a failed `freq` no longer contributes
  wrong ZPE/`U`/`H`/`G`/Gibbs numbers.

### Documentation

- Rebuild and validate docs, CLI references, and agent skills for TS/IRC recovery,
  cluster construction, backends, CIF/large structures, and provenance.
- Make the shipped example runner executable, fail-fast, and independent of the
  caller's working directory; enforce those properties in docs quality checks.
- Keep generated usage synopses in static option validation while excluding
  their `[OPTIONS]...` placeholders from executable documentation smoke tests.
- Run trajectory smoke and strict Sphinx/CFF validation in CI without passing skips.

## [0.4.11] — 2026-07-13

### Changed

- UMA now rejects `workers > 1` together with an explicit analytical Hessian
  request before loading the model. Use `workers = 1` or select
  `FiniteDifference`; the requested numerical method is no longer changed
  implicitly.
- `all` diagram filenames and labels are backend-neutral
  (`MLIP` / `DFT//MLIP`), and summaries record both `mlip_backend` and
  `mlip_model` without an UMA-specific model field.

### Documentation

- Corrected `sp` and MCP Hessian documentation: UMA, ORB, MACE, and AIMNet2
  support analytical Hessians.
- Clarified that `all --dry-run` runs extraction in a temporary directory when
  `--center` is set to validate derived charge and electron parity, while no
  computational stage or persistent output is produced.

## [0.4.10] — 2026-07-13

### Changed

- Metadata-only release of the v0.4.9 code after simplifying `CITATION.cff` for
  Zenodo ingestion.

## [0.4.9] — 2026-07-10

### Changed

- **`--precision` now defaults per backend instead of globally to fp32: ORB and MACE
  run fp64 when no precision is given, UMA keeps fp32.** ORB's fp32 is the reduced
  `float32-high` (TF32) matmul mode and MACE ships `default_dtype="float64"`
  upstream. Pass `--precision fp32` explicitly to select the reduced-precision
  screening configuration.
- **Default TS optimizer: RS-I-RFO → RS-P-RFO** (the `hess`/`heavy` alias).
  RS-I-RFO remains available via `--opt-mode rsirfo`.

### Fixed

- **`--precision fp64` was silently downgraded to `float32-high` (TF32) for ORB in every pipeline
  child stage — geometry, Hessian, IRC, scan — inflating ORB imaginary-mode counts.** The `all`
  pipeline propagates the run precision to its child CLIs by writing `calc.precision` into the
  per-run config (`_write_args_yaml_with_freeze_atoms`) and invoking them (`tsopt`, `freq`, `opt`,
  `irc`, `scan`) via `_run_cli_main` with `--config` but *not* `--precision`. Each child dispatched a
  precision to backend-specific kwargs only when the `--precision` **flag** was passed, so the
  config-borne `calc.precision` was never dispatched and ORB fell back to its default `float32-high`
  (TF32) matmul precision even under `--precision fp64`. The TS optimizer therefore optimized on a
  TF32 potential and cached a TF32 Hessian (`hessian_cache`) that the freq step reused — its
  finite-difference noise surfaced as ~10 spurious low (−20…−250 cm⁻¹) imaginary modes, so ORB
  transition states were misclassified as higher-order saddles (HOSP) in the benchmark. UMA was
  unaffected (its unified `fp64` token equals its backend kwarg value); MACE was unaffected (its
  `default_dtype` defaults to `float64`). Fixed by a shared `apply_effective_precision` helper — the
  `--precision` flag still wins, but the config's `calc.precision` is dispatched when the flag is
  absent (a guard leaves already backend-dispatched values untouched) — wired into every workflow
  CLI that consumes a precision: the pipeline children `tsopt`/`freq`/`opt`/`irc`/`scan` **and the
  MEP drivers `path_search`/`path_opt`** (so the reaction path, its highest-energy image, and the TS
  starting guess are computed at the requested precision too), plus the standalone
  `sp`/`scan2d`/`scan3d` entry points. Verified end-to-end: a fixed-pipeline fp64 ORB `c04` TS
  returns 1 imaginary (was 11), matching an independent bare fp64 recompute.
- **MACE ignored its own `float64` default and ran fp32 unless `--precision fp64` was
  passed by hand.** The calculator config carried a literal `"fp32"` default, which
  was indistinguishable from an explicit `--precision fp32`; it dispatched
  `default_dtype="float32"` and left `MACE_BACKEND_DEFAULTS["default_dtype"]` unused,
  since backend defaults only fill keys still at their UMA value. Unspecified
  precision now resolves through an `"auto"` sentinel.
- **ORB precision string is normalized before it reaches the loader.** A `--config`
  YAML `calc.precision: float32` (or `fp32`/`fp64`) previously bypassed the unified
  dispatch and was passed verbatim; orb_models silently demotes the invalid
  `"float32"` to the slow `"highest"` matmul mode, which also blocks the
  double-backward analytical Hessian. Aliased to `float32-high` / `float64`.
- **ORB no longer silently drops a requested precision when the model loader fails.**
  The loader fallback chain retried with `precision` (then `device`) removed, so a
  failed fp64 load could succeed at orb_models' default precision unnoticed. Only the
  optional `compile` kwarg is probed-and-dropped now; a load that fails with
  `precision` raises.
- **Custom (`--calc-file`) backend now sets `charge`/`spin` in `atoms.info` per frame.**
  A user ASE Calculator that reads them (any OMol-style wrapper) previously ran
  neutral/singlet, matching the ORB/MACE backends' existing behaviour.
- **`summary.json` `mlip_backend` records the backend name, not the model.** It stored
  the model string (and `"unknown"` for `--calc-file` runs); `mlip_backend`
  now reports `uma`/`orb`/`mace`/`aimnet2`/`custom`, while `mlip_model`
  separately records the selected checkpoint.
- **Explicit UMA analytical Hessians are no longer silently downgraded when
  `workers > 1`.** This incompatible combination now raises before model
  loading, with instructions to select FiniteDifference or `workers=1`.
- **`--backend-model` supplied via a `--config` YAML is now honoured.** The call sites
  guarded the dispatch helper on the CLI value being non-`None`, so a YAML-only
  `calc.backend_model` was dropped and the run silently used the backend's default
  model. `sp` also switched from an inline assignment to the shared helper.
- **Additional correctness and reporting fixes** (none change the default-UMA benchmark
  classification, but they could mislead `all`/`extract`/`dft`/`scan` consumers):
  - `all`: the `rate_limiting_step` headline barrier in `summary.json` was the un-refined MEP band
    value while labeled with the refined method (`UMA`/`UMA_Gibbs`); it now reports the
    TSOPT+IRC-refined barrier matching the method, keeping the raw value as `mep_barrier_kcal`.
    Config-borne precision now reaches the in-process shared calculator. Gibbs diagrams no longer
    silently fall back to electronic energies (mislabeled "+ Thermal Correction") when
    thermochemistry is unavailable; `--dump False` no longer suppresses the thermo channel; the
    single-TS `--dft` branch no longer drops the DFT//UMA Gibbs.
  - `extract`: the terminal-cap charge correction no longer double-counts Amber terminal residue
    names (e.g. `CGLU`); an explicit `--ligand-charge` matching no residue now warns instead of being
    silently ignored; the multi-structure atom-order guard now raises on any full-signature mismatch
    (a swapped middle atom no longer slips past the first/last-10 spot-check).
  - `dft`: split-form `dft.func`/`dft.basis` from a `--config` YAML are no longer overwritten by the
    default combined `func_basis`.
  - `scan`: per-step energies are recorded unbiased (bare PES) instead of carrying the harmonic-bias
    penalty; `scan2d`/`scan3d` evaluate energy from Cartesian coordinates (fixing NaN/garbage for the
    `redund`/`dlc`/`tric` coordinate types).

### Documentation

- Corrected the `--workers` help on every subcommand: an analytical Hessian request
  with `workers>1` raises a clear error instead of silently changing the requested
  Hessian method.
- Added TS/IRC recovery guidance and manual cluster-boundary rules to the user
  documentation and agent skills. Recursive `--refine-path True` remains off by
  default because a poor path can be split into unnecessary, expensive segments.

## [0.4.8] — 2026-07-07

### Changed

Release of the 0.4.4–0.4.6 changes listed below.

## [0.4.6] — 2026-07-07

### Fixed

- **`--precision` was not applied to the in-process calculators.** The `all` workflow's shared calc
  config feeds the in-process `create_calculator` calls (TS re-evaluation, pre-alignment, R/P/TS
  endpoint energies that produce the reported barrier), but `_build_calc_cfg` was building it
  without applying `--precision`, so those calculators ran at the default fp32 even under
  `--precision fp64` (the MEP/TSopt/IRC/freq subprocesses honored fp64 via the args YAML) — an fp32
  electronic barrier on top of fp64 geometry and thermal corrections. Now applies `--precision` via
  the backend-aware `apply_precision_to_calc_cfg` helper (handles orb/mace key names, rejects
  aimnet2 + fp64). The default (`--precision fp32`) is unchanged.

## [0.4.5] — 2026-07-07

### Fixed

- **`--backend-model` was not applied to the in-process calculators — the reported barrier, not
  just the summary.** The `all` workflow's shared calc config feeds both the run summary
  (`mlip_backend` / `UMA model:`) and the in-process `create_calculator` calls (TS re-evaluation,
  pre-alignment, R/P/TS endpoint energies), but `_build_calc_cfg` was building it without applying
  `--backend-model`. A `--backend-model uma-s-1p1` run therefore used the DEFAULT UMA model for the
  reported electronic barrier even though the MEP/TSopt/IRC/freq subprocesses (via the args YAML)
  used the requested model — a mixed-model barrier, not merely a mislabeled summary. Now applies
  `--backend-model` via the same `apply_backend_model_to_calc_cfg` helper the `path-search`
  subcommand already uses. `path-search` and the default (no-override) case were unaffected.

## [0.4.4] — 2026-07-06

### Changed

- **Default TS optimizer is once again RS-I-RFO** (Restricted-Step Image RFO), reverting the
  RS-P-RFO default introduced in 0.4.2. `hess`/`heavy` resolve to `rsirfo`
  again; RS-P-RFO stays available via
  `--opt-mode rsprfo`, TRIM via `--opt-mode trim`.
- **Default UMA model is now `uma-s-1p2`** (was `uma-s-1p1`). Other models
  (`uma-s-1p1`, `uma-m-1p1`, MACE-OMOL,
  Orb-v3-omol) remain selectable via `-b` /
  `--backend-model` / config. Centralized in a single constant `DEFAULT_UMA_MODEL`
  (`pdb2reaction/core/defaults.py`).

## [0.4.3] — 2026-07-06

### Fixed

- **ORB analytical Hessian failed with a donated-buffer error on some environments.**
  `OrbCalculator._compute_analytical_hessian_ev` builds the Hessian via a double backward
  (`torch.autograd.functional.hessian`). Where Orb's conservative model / the torch aot_autograd
  stack enables the donated-buffer optimization, the second backward raised *"This backward
  function was compiled with non-empty donated buffers which requires create_graph=False and
  retain_graph=False."* The precision guard (`float32-high`/`float64`) was **not** sufficient — the
  optimization fires even at float64 on affected torch/orb builds. Now explicitly sets
  `torch._functorch.config.donated_buffer=False` for the duration of the Hessian and restores it
  afterward. It is a no-op where the optimization is not enabled, and fixes
  `--hessian-calc-mode Analytical` with `-b orb`. The failure is environment-dependent (it appears
  only with certain torch/orb builds; it does not reproduce with torch 2.8.0 / orb 0.5.5).

## [0.4.2] — 2026-07-05

### Changed

- **Behavior change (default):** the default TS optimizer is now **RS-P-RFO** (Restricted-Step
  Partitioned RFO, Banerjee), changed from RS-I-RFO. This affects `tsopt --opt-mode hess` (the
  default) and the `all` TSOPT / post-IRC stage. RS-I-RFO remains available via
  `--opt-mode rsirfo`. The `hess`/`heavy`
  aliases now resolve to `rsprfo`; `rsirfo` is a distinct explicit alias. All three RFO-family
  optimizers still share the `rsirfo` YAML block. Docs updated throughout.

## [0.4.1] — 2026-07-05

### Changed

- Documentation/CLI corrections to match the code (tsopt `--opt-mode` aliases include
  `trim`/`rsprfo`; MACE install note; `create_ase_calculator` kwargs; `--radius-het2het` help).

### Fixed

- **Charge/spin were silently dropped on the pysisyphus MLIP path.** `AtomicData.from_ase`
  was called without `r_data_keys`, so fairchem-core ≥2.x ran every UMA calculation at
  charge=0/spin=0 regardless of `-q`/`-m` (a regression against older fairchem, which read
  `atoms.info` unconditionally). Now passes `r_data_keys=["spin","charge"]`: charge is honored
  and `spin` is the spin multiplicity (2S+1). The ASE/DMF path was unaffected.
- `--opt-mode trim` crashed with frozen atoms (partial Hessian); TRIM now reduces the gradient
  to and expands the step from the active subspace, like RS-I-RFO / RS-P-RFO.
- The DMF path optimizer was pinned to fp32 while the HEI was ranked at the requested precision;
  `create_ase_calculator` now honors `--precision`. `--mep-mode dmf` now errors under `--solvent`
  (the ASE path has no implicit-solvent wrapper) and points to `--mep-mode gsm`.

## [0.4.0] — 2026-06-28

### Added

- `--calc-file PATH` (with `--calc-factory NAME`): load an arbitrary ASE
  Calculator from a user Python file as a `custom` backend — usable on every
  subcommand and forwarded through the `all` pipeline. Couple GFN-xTB, DFTB+,
  ORCA, or any ASE-compatible engine without modifying the package; energy /
  forces follow the ASE eV / eV·Å⁻¹ contract and Hessians use the
  finite-difference path. See `docs/backends.md`.
- `--backend-model NAME` flag on every backend-using subcommand (`opt`,
  `tsopt`, `freq`, `irc`, `scan` / `scan2d` / `scan3d`, `path-opt`,
  `path-search`, `sp`, `all`) to override the model variant for the selected
  `--backend` (e.g. `--backend uma --backend-model uma-s-1p2`), routed to the
  backend's `model` kwarg. Previously settable only through `--config` YAML.
- `--deterministic` flag on every compute subcommand (`opt`, `tsopt`,
  `freq`, `irc`, `scan`, `scan2d`, `scan3d`, `path-opt`, `path-search`,
  `all`, `sp`) for bit-reproducible GPU runs (deterministic algorithms +
  an `index_reduce_` shim). Process-global, slower, and fails loud if the
  build cannot honour it; `PDB2REACTION_STRICT_DETERMINISTIC=1` is the env-var
  equivalent. Verified bit-identical energy and forces on uma / orb / mace.
- `docs/reproducibility.md` documenting the determinism / precision model
  and the per-backend reproducibility guarantees.
- `tests/test_help_grouping.py` locks the four-bucket `--help` section
  rendering + order.
- `result.json` / `summary.json` envelope now carries
  `schema_version: "1.0"` and `write_result_json` mirrors every per-stage
  `result.json` payload to a sibling `summary.json` so agents can
  converge on a single filename across every subcommand. `result.json`
  is preserved for back-compat. `RESULT_JSON_STATUS_VALUES` enumerates
  the allowed `status` strings.
- Structured error envelope when a subcommand fails: the JSON envelope
  now carries `error_class_chain` (MRO names), `error_module`, and
  `error_label` alongside the legacy `error` / `error_type` / `status`
  keys, so MCP clients can pattern-match the exception hierarchy
  without parsing text.
- `docs/output-layout.md` (new): single-page reference for the filename
  conventions per subcommand + agent recipe for reading `summary.json`
  with class-chain pattern matching. `docs/json-output.md` and
  `docs/mcp_server.md` updated with the schema_version, summary.json
  mirror, and error envelope semantics.
- `tests/test_write_result_json.py`, `tests/test_error_envelope.py`
  (~6 tier-1 assertions) lock in the new envelope contracts.
- `pdb2reaction.workflows._all_helpers` (new module) provides the
  landing zone for `pdb2reaction.workflows.all.cli()` decomposition.
  Currently exposes:
    - `build_energy_level_dict` (factors the 4-way R/TS/P energy-level
      dict duplication out of cli() — same shape for UMA / Gibbs /
      DFT / Gibbs-DFT entries, now in one place).
    - `build_pipeline_summary_payload` (factors the inner body of
      `_write_pipeline_summary_log` for unit-testability).
- `tests/test_all_helpers.py` (5 cases) pins the extracted helper
  contracts (energy-level kcal projection + no-input-mutation, summary
  payload shape, DFT-disabled path drops dft_func_basis, AllContext
  signature drift guard).
- `AllContext` frozen dataclass added to `_all_helpers`: bundles the
  65 `pdb2reaction all` CLI parameters in declaration order.
- `pdb2reaction.workflows._path_yaml_helpers` (new module):
  `apply_single_opt_yaml_layer` extracted from the 44-LOC nested
  closure that previously lived (verbatim) in both `path_opt.cli()`
  and `path_search.cli()`. Both sites now delegate to the shared
  helper.
- `pdb2reaction.mcp._runner` exposes `SubcmdResultDict` (TypedDict),
  `MCP_SUBCMD_RESULT_SCHEMA_VERSION = "1.0"`, and
  `MCP_SUBCMD_RESULT_STATUSES` enum; `SubcmdResult.to_dict` now emits
  `schema_version` so MCP clients can pin the contract.
- Smoke `tests/smoke/run.sh` expanded with per-stage `--coord-type
  {dlc,redund,tric}` + `--precision fp64` test coverage
  (test52a/d/g/j/k/m); test52 itself capped at `--max-cycles 5 --no-
  tsopt/thermo/dft` so the DLC code path is exercised without the
  multi-hour convergence the uncapped run requires.
- Smoke model-based complex scans now pass explicit boundary
  `--freeze-atoms` for the generated `p_complex_model.pdb`, and add
  complex-model DLC regressions (test68/69) so frozen-DOF internal-coordinate
  paths are not covered only by small-molecule inputs.
- `--precision fp32|fp64` accepted on every calculator-constructing
  subcommand. The flag was previously available only on `tsopt / freq /
  irc / sp`; it now also covers `opt / all / path-opt / path-search /
  scan / scan2d / scan3d`. For `all`, the value propagates to every
  child stage through the shared args YAML, so a single top-level
  switch covers the full pipeline.
- `--irc-pos-def` (IRC convergence guard requiring PSD mass-weighted
  Hessian) is opt-in on `irc`; blocks the IRC "shoulder" false
  convergence where the rms-only criterion calls success before
  reaching the local minimum.

### Changed

- **Behavior change (default):** `all --refine-path` now defaults to `False`.
  The `all` pipeline's MEP stage runs a single-pass `path-opt` by default; pass
  `--refine-path True` to run the recursive `path-search` (automatic multi-step
  bond-change segmentation), which was the previous default. The default MEP
  work directory is now `_work/path_opt/` (was `_work/path_search/`). The
  standalone `path-search` subcommand is unchanged. Docs/skills updated
  throughout to reflect the new default.
- `--dft-func-basis` is now surfaced in the primary `pdb2reaction <subcmd>
  --help` (previously only under `--help-advanced`), so the DFT//MLIP
  functional/basis is discoverable without the advanced listing.
- `--precision fp64` now also forces the Hessian to fp64 (`hessian_double`)
  so the optimiser / eigen linear algebra cannot silently run in a lower
  precision than the model; a config that set `hessian_double=False` under
  fp64 is overridden with a warning.
- AIMNet2 now rejects both `--precision fp64` (its model inputs are cast to
  float32 upstream) and `--deterministic` (its forces come from a custom
  CUDA kernel outside torch's deterministic-algorithms control), with clear
  errors instead of running misleadingly.
- The `all`-pipeline determinism check in the smoke suite is now an
  informational monitor (reports drift, does not gate); bit-exactness is an
  opt-in via `--deterministic`, not a default guarantee.
- `--help` of `pdb2reaction` now groups subcommands under semantic
  sections ("Pipelines" / "Pipeline stages" / "Inputs & topology" /
  "Analysis") in a configurable, deterministic order; subcommands not
  listed in any section fall through to a trailing "Other" bucket so
  we never hide an entry silently.
- CLI exception renderer appends `Try 'pdb2reaction <subcmd> -h' for
  help.` to every user-input-style error so first-time users see a
  recovery path, and routes the full traceback through
  `logging.getLogger(...).exception` so log scrapers / `-v` users get
  the structured record alongside the terminal echo.
- Repo-wide ruff `F401` sweep: removed 29 unused imports including the
  unused `warnings` shadow in `backends/__init__.py`.
- `docs/cli-conventions.md` now spells out the four permanent boolean
  forms (`--flag` / `--no-flag` / `--flag True/yes/1/on` /
  `--flag False/no/0/off`) and adds a "Contributing a new bool flag"
  section pointing at the `add_*_option` factory + `_COMMAND_BOOL_*`
  registries.
- `docs/architecture.md` lists the actual `pdb2reaction/workflows/`
  files (the previous text referenced workflow modules that do not
  exist in this repo) and refreshes the per-file LOC numbers cited
  in §2.3.

### Removed

- **BREAKING:** Flat-top compatibility shim layer removed. The package now
  lives under 6 layer directories (`cli/`, `workflows/`, `domain/`,
  `backends/`, `io/`, `core/`); the shims at `pdb2reaction/<file>.py` that
  re-exported the new locations have been deleted in this release. External
  code must migrate dotted imports to the layered paths:

  | Old (removed)              | New                                |
  |----------------------------|------------------------------------|
  | `pdb2reaction.{all,opt,tsopt,freq,irc,scan,scan2d,scan3d,path_opt,path_search,extract,dft}` | `pdb2reaction.workflows.<same>` |
  | `pdb2reaction.align_freeze_atoms` | `pdb2reaction.workflows.align_freeze` |
  | `pdb2reaction.scan_common` | `pdb2reaction.workflows.scan_common` |
  | `pdb2reaction.harmonic_constraints` | `pdb2reaction.workflows.restraints` |
  | `pdb2reaction.{defaults,utils}` | `pdb2reaction.core.<same>`     |
  | `pdb2reaction.uma_pysis`   | `pdb2reaction.backends.uma`        |
  | `pdb2reaction.{bond_changes,bond_summary,add_elem_info}` | `pdb2reaction.domain.<same>` |
  | `pdb2reaction.{energy_diagram,trj2fig,hessian_cache}` | `pdb2reaction.io.<same>` |
  | `pdb2reaction.fix_altloc`  | `pdb2reaction.io.pdb_fix`          |
  | `pdb2reaction.summary_log` | `pdb2reaction.io.summary`          |
  | `pdb2reaction.cli_utils`   | `pdb2reaction.cli.decorators`      |
  | `pdb2reaction.{bool_compat,default_group}` | `pdb2reaction.cli.<same>` |
  | `pdb2reaction.advanced_help` | `pdb2reaction.cli.help_pages`    |

  The `pdb2reaction` console-script CLI is unaffected — only Python imports change.
- `--trust-band` / `--hessian-window` / `--weighted-trust` CLI flags
  (and their `add_*_option` factories). The vendored
  pysisyphus `HessianOptimizer` kwargs are left dormant; no
  behaviour change since defaults were always legacy.

### Fixed

- Bond-change detection (`domain/bond_changes.compare_structures`) is now
  row-chunked instead of building dense N×N distance matrices, removing a CUDA
  out-of-memory failure on large solvated clusters (~20k+ atoms) during
  `path-search` / `scan` kink detection on 16–24 GB GPUs.
- OPC / TIP4P 4-point water with a virtual site (Amber `EPW`, element `EP`) is
  now tolerated by the structure readers instead of crashing on the massless
  extra point.
- MCP `run_single_point_dft` emitted `--functional` / `--basis` (two flags
  the `dft` CLI does not accept) so every call failed; it now passes the
  single combined `--func-basis FUNC/BASIS` argument.
- `MLIPCalculator.__init__` no longer swallows malformed `freeze_atoms`
  input with `except Exception: freeze_iter=[]`. A typo in the CLI
  string used to silently un-freeze every atom and let TS opt walk
  through what the user thought was frozen. Narrowed to (TypeError,
  ValueError) and raises with the offending value.
- `MLIPCalculator._compute_full_hessian_au` referenced `torch` but the
  module never imported it; any analytical-Hessian backend that
  returned a torch tensor would crash with `NameError: torch is not
  defined`. Added the missing `import torch`.
- `path_search._run.freeze_atoms_for_log` pre-initialised before its
  inner try block; the comprehension is also assigned later in the
  nested function, so Python treats the name as local and the previous
  raise hit `UnboundLocalError` instead of falling back to the empty
  list from the cli() scope.
- `workflows/all.py` GPU-release block before the DFT subprocess fork
  rebinds names to `None` explicitly instead of calling
  `del locals()[name]` — the latter is a CPython no-op (locals()
  returns a copy of the frame namespace) and the torch.nn.Module
  references stayed pinned through the subsequent gc.collect() +
  empty_cache(), so the subprocess started with the GPU still occupied.

### Documentation

- Documented that the `[orb]` extra's `torch_scatter` has no PyPI binary wheel
  (sdist only, fails under PEP517 build isolation): install from PyG's
  prebuilt-wheel index, e.g.
  `pip install "pdb2reaction[orb]" -f https://data.pyg.org/whl/torch-2.8.0+cu129.html`.
- Switched the README overview image to an absolute URL so it renders on PyPI.

## [0.3.10] — 2026-05-17

### Changed

- AI-agent skill bundle moved from `.claude/skills/` to top-level `skills/` so non-Claude agents (Codex, Cursor, aider, …) can read the same instructions. Copy the directory into your project (e.g.\ as `.claude/skills/` for Claude Code) to activate. README / docs / drift-check scripts updated.

### Fixed

- `scan` / `scan2d` config precedence now matches the other subcommands: `defaults < --config (YAML) < CLI`. Previously `build_scan_configs` applied the YAML configuration *after* the CLI-derived values, so a `--config` file silently overrode explicit CLI options (e.g. `--thresh`, `--bias-k`, `--workers`) for scans. Runs that pass options only on the CLI (or only via YAML) are unaffected. Added `tests/test_scan_precedence.py`.

### Documentation

- Corrected the `--workers` help string across all subcommands (and the generated CLI reference): `>1` does not make Hessian computation unsupported — the analytical (autograd) Hessian is unavailable and pdb2reaction silently uses the FiniteDifference Hessian instead.
- `energy-diagram` docs (EN/JP): the renderer is Plotly, not Matplotlib.
- `quickstart-all` (JP): removed the nonexistent `--irc` toggle; IRC validation runs automatically as part of `--tsopt` (matches the EN page).

## [0.3.9] — 2026-05-11

Default-value alignment plus removal of the `--resume` flag.

### Changed

- `SEARCH_KW.max_nodes_segment` 10 → 20.
- `path-search`/`path-opt` `--preopt` default `False` → `True` (matches `all`).
- `path-opt` `--fix-ends` default `False` → `True` (matches `GS_KW`).
- `MLIPCalculator` (and all backend subclasses) `return_partial_hessian` / `out_hess_torch` class-kwarg defaults `False` → `True` (matches `CALC_KW_DEFAULT`).
- Revised documents (EN+JA).

### Removed

- **BREAKING:** `pdb2reaction all --resume / --no-resume`. The resumed-run path silently dropped per-segment TSOPT energies, UMA reference energies, freq thermal corrections, and DFT results from aggregate diagrams and `summary.json`; sentinel checks were existence-only (no integrity verification, no parameter-identity comparison) and the TS-only branch consumed prior outputs without checking the input PDB. To pick up a walltime-truncated run, invoke the standalone subcommands (`pdb2reaction tsopt / irc / freq / dft`) against the segment outputs `all` already produced.

### Fixed

- `path-search` writes all stage artefacts (stopt/lbfgs/rfo) to `-o` instead of leaking preopt to `./result_opt/`.
- `all` no longer overrides YAML `stopt.max_cycles` / `gs.climb` when user did not pass the corresponding flag.
- `OrbCalculator.__init__` exposes `out_hess_torch` explicitly (parity with MACE/AIMNet2).

## [0.3.8] — 2026-05-01

### Added

- `pdb2reaction dft --lowmem/--no-lowmem` (default `True`): closed-shell GPU SCF now uses `gpu4pyscf.dft.rks_lowmem.RKS` (direct-JK, no density fitting). Open-shell / CPU / older `gpu4pyscf` paths fall back to standard `RKS`/`UKS`. YAML key `dft.lowmem`.

### Changed

- Closed-shell GPU DFT defaults switch from DF + standard `RKS` to direct-JK `rks_lowmem.RKS`. Absolute energies shift by sub-mHa; pass `--no-lowmem` to reproduce v0.3.6/v0.3.7 numbers.
- Documentation pruned (EN+JA): per-command pages drop redundant Summary↔At a glance↔intro repetitions, version-stamp annotations are moved to this CHANGELOG, and decorative `---` separators between H2 headings are removed (~130 across docs/).

### Fixed

- `OrbASECalculator` default precision changed from `'float32'` (silent slow path, blocks autograd Hessian) to `'float32-high'`, matching `OrbCalculator`.
- `dft.py` exception handler: `out_dir_path` is now pre-bound before YAML override resolution, so `apply_yaml_overrides` failures no longer mask the original exception with `NameError`.
- `freq.py` analytical-Hessian path now clones the result before mass-weighted projection, preventing in-place mutation of the cached Geometry Hessian.
- `freq.py` `prepared_input` cleanup span widened so the temp file is removed even when an exception fires before the main try block.
- `solvent.py`: when the wrapped backend returns a torch GPU tensor for the Hessian, it is detached to CPU/numpy before adding the xTB delta correction (previously raised on UMA + analytical + GPU + solvent).
- `path_opt.py` finally block: `shared_calc = gs = geoms = None` indent corrected so it runs once outside the cleanup loop.
- `summary_log.py`: `nu_imag` resolution no longer treats `0.0` as missing (was `or`-chain falsy fallback); `seg_NN` tag fallback width unified to `:03d`.
- Documentation realigned with source: `uma-pysis.md` `return_partial_hessian` default is `False` (not `True`); `scan2d` output filenames are distance-tag (`point_iDDD_jDDD`, `DDD = round(d × 100)` Å), not step indices; `all.md` output tree expands `models/model_<input>.pdb`, `freq/{R,TS,P}/`, and `tsopt_single/` subdirectories; `path-opt.md` lists `final_geometries.pdb` (no `_trj` suffix) and adds `.gjf` companion; `path-search.md` adds `mep_seg_NN`, `hei_seg_NN`, `hei_w_ref_seg_NN.pdb`, `mep.gjf` to the output tree; JA `troubleshooting.md` charge-mapping example now includes the missing `extract` subcommand; JA `getting-started.md` adds the missing Agent Skills section.
- Internal cleanup: removed unused `CliArgBuilder` class and dead YAML-merge trampolines in `all.py`; removed legacy argparse `main()` in `add_elem_info.py`; made the `defaults.py` module docstring self-contained; `extract.py` `if api==True:` → `if api:`.
- Tests: `test_summary_log.py` no longer skips silently when `fairchem` is absent; unused imports removed from 4 test files.

## [0.3.7] — 2026-04-28

### Added

- `glossary.md` (EN+JA): `DFT//MLIP` entry.
- `yaml-reference.md` overview: `rsirfo` "Used by" lists `tsopt, all` (was `tsopt`).
- `getting-started.md` "Important CLI options": `--opt-mode-post grad|hess` (`all`-only).

### Changed

- Docs restructured for newcomer onboarding (EN+JA): goal-based 4-card "Start here" map on `docs/index.md`; unified 5-bullet "At a glance" block on all 11 calculation command pages; unified Quickstart template; `getting-started.md` workflow-modes table + flag matrix trimmed; `installation.md` split into Required vs Optional with the MACE+UMA conflict promoted to a `{warning}`; `dft.md` size/OOM caveats consolidated into a single "Practical limits" subsection.
- Reduced reference duplication and cross-linked the current owners for these
  contracts: `--selected-resn` ID-vs-name (`cli-conventions.md`
  `(selected-resn-takes-ids)`), `--opt-mode` polysemy
  (`(opt-mode-semantics)`), `--engine` / `--dft-engine` alias
  (`(engine-vs-dft-engine)`), exit codes (`(exit-codes)`), TS thresholds
  (`glossary.md` `(imaginary-mode-thresholds)`), and scan-list syntax
  (`(scan-list-spec)`).
- Command pages (`tsopt`, `path-search`, `path-opt`, `opt`, `freq`, `irc`) no longer reproduce the YAML schema; canonical schema lives in `yaml-reference.md`. ~1500 lines of duplication removed; only command-specific overrides remain inline.
- `recipes-common-errors.md` is now a symptom→page router; detailed fixes live in `troubleshooting.md`.

### Fixed

- `docs/ja/extract.md`: typo `:electric` → `:charge`.
- `docs/ja/cli-conventions.md` `--selected-resn`: previously claimed silent no-match; corrected to match the actual `ValueError` raised when residue-name tokens are passed.
- `docs/yaml-reference.md` IRC: removed redundant `calc.return_partial_hessian` bullet duplicating the preceding line (EN+JA).
- `docs/ja/getting-started.md`: corrected relative path to `reference/commands/index.md`.

## [0.3.6] — 2026-04-21

### Breaking changes

- Users who relied on `examples/benchmark/` or `scripts/validate_*` should pull the benchmark set from the separate Zenodo data bundle, or keep a copy of the 0.3.5 tarball.
- Runs that implicitly depended on `--hessian-calc-mode Analytical` silently falling back to finite differences on Orb / MACE / AIMNet2 will now compute true analytical Hessians. Set `--hessian-calc-mode FiniteDifference` explicitly to restore the old behavior.

### Added

- GPU-resident analytical Hessian for all four backends (Orb, MACE, AIMNet2 in addition to UMA); previously only UMA provided a native analytical Hessian and the other backends silently fell back to finite differences when `--hessian-calc-mode Analytical` was requested. The backend-level silent fallback is removed — Orb / MACE / AIMNet2 now either produce an analytical Hessian or raise `BackendError`. The long-standing worker-level downgrade (UMA multi-worker path uses finite differences regardless of `hessian_calc_mode`) is unchanged and remains documented in `docs/uma-pysis.md` and `docs/yaml-reference.md`.

### Changed

- Orb backend default precision: `float32` → `float32-high` (higher-precision matmul on Ampere+).
- Documentation: EN/JA synchronized (analytical-Hessian backend coverage, Orb description, MyST cross-references) across `README.md`, `docs/*.md`, and `docs/ja/*.md`. Sphinx HTML now builds with zero warnings.
- Output tree: per-segment `tsopt/` → `ts/`; `structures/` subdirectory added under each `post_seg_NN/`.

### Removed

- `examples/benchmark/` and `scripts/validate_benchmark.py` / `scripts/validate_summary.py`. The 6-enzyme / 23-step cluster-model benchmark now ships as a separate Zenodo data bundle, not as part of the software repository.

### Fixed

- Zenodo DOI typo in `README.md` and `CITATION.cff`: `10.5281/zenodo.19197878` (unrelated record by another author) → `10.5281/zenodo.19197865` (pdb2reaction concept DOI).
- TS optimization: reverted the TR (translation/rotation) projection that destabilized convergence on link-hydrogen-capped clusters.
- Orb backend description in `README.md` and `troubleshooting.md` (EN + JA): the old "higher failure rate / SVD failures" wording did not describe the current post-analytical-Hessian behavior; reworded to "correctly identifies the reaction coordinate but TS typically carries extra small imaginary modes".
- Sphinx cross-reference warnings: several `file.md#anchor` call sites converted to `{ref}...<label>` form.
- `tests/smoke/test.md`: test count 35 → 41 (run.sh has `test1` .. `test41`); rows 36–41 and the dry-run block realigned with actual indices.

## [0.3.5] — 2026-04-13

### Added

- Energy plateau convergence fallback for optimizers stuck on flat PES (range-based criterion, threshold 1e-4 au).
- `_all_mw_freqs_cm` helper for TS imaginary-mode tracking (commented debug prints).

### Changed

- `--refine-path` default reverted to `True` (recursive `path-search` is again the primary MEP mode under `pdb2reaction all`).
- `trust_max` lowered from 0.20 to 0.10 for RFO / RS-I-RFO optimizers for MLIP stability.
- Energy-plateau convergence criterion switched from mean to range with threshold 2e-4 au, and skipped for chain-of-states optimizers.
- DFT stage now runs as a subprocess to avoid libcusolver conflicts with PyTorch; releases calculator/result refs and frees GPU memory before the subprocess.
- DFT output shows GPU device name and CPU thread count.
- Doc version bumped to v0.3.5; `def2-svp` recommended as OOM workaround for large systems.

### Fixed

- PDB trajectory conversion: `MODEL`/`ENDMDL` missing on first frame.
- Preopt output directory overwrite across segments (include segment name in tag).
- Error `result.json` now written on every CLI subcommand failure.
- Graceful handling of DFT failure (skip diagrams, expose status in summary).
- EulerPC corrector integration loop: safety guards against NaN / zero-norm.
- Tangent normalization and SVD align guarded against NaN / zero.
- Removed internal pysisyphus reference from `--input` help text.
- Docs: quickstart paths, troubleshooting, exit codes, `track_mode_by_overlap`, `dft/` in output tree, `scan`/`path-opt`/`irc` in See Also, `path_opt → path_search`, `--model → calc.model`, `--print-parsed` scope, JA toctree captions, `yaml-reference --config` flag.

## [0.3.4] — 2026-04-05

### Added

- Global pre-alignment stage and expanded smoke tests covering it.
- Auto-ECP selection for def2 basis sets; removed `--engine auto`.

### Fixed

- Exception-safe `AMINO_ACIDS` restore via `try/finally` in `extract()`.
- `bond-summary` PDB loading: `geom_from_pdb_str → geom_from_pdb`.
- Improved xTB not-found error message with install instructions.
- Documented GPU4PySCF Blackwell OOM limitation in `dft.md` (EN/JA).

## [0.3.3] — 2026-04-05

### Added

- JSON Output Reference page (EN/JA) covering `result.json` across every subcommand.
- `--out-json` to every subcommand; `summary.yaml` migrated to `summary.json`; `result.json` enriched with status, backend, and config fingerprint.
- `--modified-residue` option to `extract` and `all` commands plus troubleshooting entry.
- Python API Reference page; bond-summary / uma-pysis integrated with API references; standalone API page retired.
- Tsutsumi et al. 2022 citation for the bezA example system.

### Changed

- `--refine-path` promoted to the default `--help` display (previously `--help-advanced`); temporarily defaulted to `False` with `path-opt` as the primary MEP path (reverted in 0.3.5).
- Renamed `pocket → model` throughout filenames, directories, identifiers, CLI help, and user messages.
- Rewrote quickstart-scan as an `all --scan-lists` workflow guide.
- `reference/yaml.md` renamed to `reference/api-reference.md`; API page rewritten.
- `-s/--scan-lists` accepts multiple values (`-s a -s b`) instead of requiring re-specification.
- README examples migrated to bezA; examples/ cross-referenced from docs.
- EN and JA documentation pages resynced (structure and content).

### Fixed

- `_resolve_device`: handle `'auto' → cuda/cpu`.
- bezA description corrected (bornyl diphosphate synthase → methyltransferase; now sourced from Tsutsumi et al. 2022).
- Resume guard, first-input handling, zero-mass, `dir()` branches, scan guard, kink HEI, `_to_json` numpy/torch support, `BOND_KW` device, bare assert, dead `dft` check, missing `tabulate` dependency.
- MACE install docs: clarify that `fairchem-core` must be uninstalled first (e3nn conflict).
- Shell quoting in `pip install` extras examples (use double quotes).
- Documentation polish (EN + JA): JA UMA hard-code, benchmark GPU spec, pipeline diagram, path-search See Also, Stage 4 guard, `UMA → MLIP` label.

## [0.3.2] — 2026-03-24

### Added

- CITATION.cff with author + software co-author metadata for v0.3.2.
- `--verbose` flag to smoke test commands.
- Leading blank line before config blocks for readability; defaults filtering on bond/DMF blocks.
- Auto-shortening of absolute paths in all CLI output via `click.echo` patch.

### Changed

- RFO / RS-I-RFO trust-radius defaults lowered for MLIP stability; docs updated accordingly.
- Removed `--verbose` flag from command middle positions (now group-level / end-of-command).
- Shortened imaginary-mode filenames: `final_imag_mode → imag`.
- IRC initial-displacement clamp increased from 0.5 to 3.0 au.

### Fixed

- `click.echo` double blank lines: `_patched_echo` suppresses consecutive blanks; `pretty_block` spacing adjusted; section banners de-paded.
- IRC bisection: eliminated in-place mutation of initial displacement.
- JA doc defaults synced; `--scan-preopt` / `--scan-endopt` defaults; `--preopt` default (False → True).
- Theme toggle: document-level capture; 3-state → 2-state (light ↔ dark).
- `_patch_click_echo` definition order (NameError on import).
- `--verbose` flag semantics reconciled; always show full config dump.
- `reference/commands` and `reference/yaml` regenerated from code to match shipped CLI.

## [0.3.1] — 2026-03-18

### Added

- `logging.getLogger(__name__)` in all CLI modules for structured logging.
- `CONTRIBUTING.md` and `CHANGELOG.md`.
- `show_default=True` on all `--backend`, `--solvent`, and `--solvent-model` CLI options.
- Coverage reporting (`pytest-cov`) in CI.
- Additional unit tests for `summary_log`, `align`, `cli_utils`, and `defaults`.
- Bidirectional scan (4-tuple) documentation for `scan` command.
- `-b/--backend` and `-o/--out-dir` options added to all subcommands.
- `--dry-run` moved to `--help-advanced` across all subcommands.
- `--solvent` promoted to primary `--help` display.
- `-s/--scan-lists` unified with `--spec`: auto-detects inline literals vs YAML/JSON file paths.

### Changed

- Centralized Click parameter-source checking via `cli_param_overridden(ctx, name)`.
- Bool options: `--flag/--no-flag` style promoted in docs and help (legacy `--flag True/False` still supported).

### Fixed

- `_mep_skipped_by_resume` variable used before definition in `all.py`.
- Temporary directory leaks in `scan2d` and `scan3d` (added `finally: shutil.rmtree`).
- All `WARNING` messages in `all.py` now write to stderr (`err=True`).
- `ja/all.md` documented wrong default for `--opt-mode` (`hess` → `grad`).
- Duplicated `_is_param_explicit` helper replaced with `cli_param_overridden` from `utils`.
- Version banner no longer printed during `--help` tab completion (`ctx.resilient_parsing` guard).
- Documentation: `--preopt` / `--endopt` default values corrected from `True` to `False` in scan/scan2d/scan3d docs (EN/JA).
