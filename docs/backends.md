# MLIP Backends

This page explains how to choose a calculation backend and lists, for each
backend, the install command, model names, precision, reproducibility settings, and Hessian
evaluation mode. The default backend is **UMA** (Meta's Universal Models for
Atoms). `-b/--backend` also selects **ORB**, **MACE**, and **AIMNet2**. All four
are machine-learning interatomic potentials (MLIPs).

## Per-backend characteristics

Select a backend with `-b/--backend` on any calculation command:

```bash
# UMA (default)
pdb2reaction opt -i input.pdb -q 0

# ORB
pdb2reaction opt -i input.pdb -q 0 -b orb

# MACE
pdb2reaction opt -i input.pdb -q 0 -b mace

# AIMNet2
pdb2reaction opt -i input.pdb -q 0 -b aimnet2
```

| backend | install | model identifier | `--precision` | analytical Hessian | multiple workers |
|---------|---------|------------------|------------------|--------------------|------------------|
| `uma` | included (`fairchem-core` ≥ 2.22 is a core dependency) + [Hugging Face login](installation.md#required) or {ref}`shared weights <backends-shared-model-dir>` | `uma-s-1p2p1` (default) / `uma-s-1p2p1-ft-d4rev` / `uma-s-1p2` / `uma-m-1p1` | `tf32` / `fp32` / `fp64` | yes (autograd) | yes |
| `orb` | separate Python 3.12 env: install pdb2reaction, then `pip uninstall fairchem-core && pip install orb-models` (UMA stays in the main env) | `orbmol-v2` (default) / `orb_v3_conservative_omol` (conservative models only, which take the forces from the energy gradient) | `tf32` / `fp32` / `fp64` | yes (autograd) | no |
| `mace` | dedicated conda env: install pdb2reaction, then `pip uninstall fairchem-core && pip install mace-torch` (UMA does not run in this env) | `MACE-OMOL-0` (default) / `MACE-POLAR-1-S` / `-M` / `-L` | `fp32` / `fp64` | yes | no |
| `aimnet2` | `pip install "pdb2reaction[aimnet]"` | `aimnet2` (default) / `aimnet2-2025` / `aimnet2-nse` / `aimnet2-pd` | `fp32` only | yes | no |

`--backend-model NAME` overrides the model variant for the selected `--backend`
(e.g. `--backend uma --backend-model uma-m-1p1`).

Models besides the defaults:

- `uma-s-1p2p1-ft-d4rev`: UMA-S-1.2.1 fine-tuned at ωB97M-D4rev on about 4M OMol25
  structures. Dispersion is included, so do not add a dispersion correction; it
  has the `omol` task only, ships no isolated-atom reference energies, and needs
  fairchem-core >= 2.24.
- `orb_v3_conservative_omol`: OrbMol-v1. `orbmol-v2` (the default) adds learnable
  per-atom charges with a long-range Coulomb term and was trained on OMol25 and
  OPoly26.
- `MACE-POLAR-1-S` / `-M` / `-L`: trained on OMol25 at ωB97M-V with long-range
  electrostatics from learned charge and spin densities, for any total charge and
  spin; they need `pip install 'mace-torch[polar]>=0.3.17'`.
- AIMNet2: `aimnet2` (wB97M-D3, the default) and `aimnet2-2025` (improved B97-3c)
  are closed-shell only; `aimnet2-nse` handles open-shell systems with the
  multiplicity from `-m`; `aimnet2-pd` (B97-3c) covers Pd, has CPCM(THF)
  solvation built into the model, and is closed-shell only.

The run prints the backend and model it loads as
`[backend] Preparing MLIP model (<backend> / <model>)...`. With the default
models the parentheses read `UMA / UMA-S-1.2.1 (OMol)`,
`ORB / OrbMol-v2`, `MACE / MACE-OMOL-0`, or
`AIMNet2 / aimnet2`.

(backends-shared-model-dir)=
### Weights in a shared directory (`PDB2REACTION_MODEL_DIR`)

Each backend downloads its weights to the user's cache on first use, and UMA
needs a Hugging Face login for that. When the weights are already in a shared
directory, set `PDB2REACTION_MODEL_DIR` to it; every user then loads them from
there, with no download and no login:

```bash
export PDB2REACTION_MODEL_DIR=/shared/mlip-weights
```

For a model of backend `uma`, `orb`, `mace` or `aimnet2`, pdb2reaction looks for
`$PDB2REACTION_MODEL_DIR/<backend>/<file>` and then
`$PDB2REACTION_MODEL_DIR/<file>`, where `<file>` is the name the backend
downloads (the end of its download URL). `PDB2REACTION_MODEL_DIR` may list
several directories separated by `:`; the first one that has the file is used. A
model whose file is in none of them is downloaded as before, and a listed
directory that does not exist is reported and skipped. For example:

```text
/shared/mlip-weights/
├── uma/uma-s-1p2p1.pt
├── uma/references/iso_atom_elem_refs.yaml
├── uma/references/form_elem_refs.yaml
├── orb/orbmol-v2-teqabfhg-20260523.ckpt
├── mace/MACE-omol-0-extra-large-1024.model
└── aimnet2/aimnet2_wb97m_d3_0.pt
```

| backend | file names | where to download them |
|---------|------------|------------------------|
| `uma` | as in `checkpoints/` (`uma-s-1p2p1.pt`, `uma-m-1p1.pt`, …) | <https://huggingface.co/facebook/UMA> (license acceptance and login) |
| `orb` | the end of the `weights_path` URL of the orb-models loader (`orbmol-v2-teqabfhg-20260523.ckpt`, `orb-v3-conservative-omol-20250820.ckpt`) | `https://orbitalmaterials-public-models.s3.us-west-1.amazonaws.com/forcefields/<file>` |
| `mace` | `MACE-omol-0-extra-large-1024.model`, `MACE-POLAR-1-S.model` / `-M` / `-L`, `MACE-OFF23_small.model` / `_medium` / `_large` | <https://github.com/ACEsuit/mace-foundations/releases> (MACE-OFF23: <https://github.com/ACEsuit/mace-off>) |
| `aimnet2` | `aimnet2_wb97m_d3_0.pt` (`aimnet2`), `aimnet2_2025_b973c_d3_0.pt` (`aimnet2-2025`), `aimnet2nse_wb97m_0.pt` (`aimnet2-nse`), `aimnet2-pd_0.pt` (`aimnet2-pd`) | `https://storage.googleapis.com/aimnetcentral/aimnet2v2/AIMNet2/<file>` (`AIMNet2NSE/` for `aimnet2-nse` and `AIMNet2Pd/` for `aimnet2-pd` in place of `AIMNet2/`) |

For UMA, also put `references/iso_atom_elem_refs.yaml` and
`references/form_elem_refs.yaml` from the same Hugging Face repository in a
`references/` directory next to the checkpoint. Without them the run prints a
warning and continues; only a single-atom system needs these reference energies.

When the weights come from the directory, the run prints
`[backend] Using local weights: <path>` after the `Preparing MLIP model` line.
When `PDB2REACTION_MODEL_DIR` is set but does not hold the file, it prints
`[backend] <file> is not in PDB2REACTION_MODEL_DIR; the backend loads its own download.`
The model name in the output and in the JSON output does not change. The
weights keep the license they are distributed under; share them only as that
license allows.

### Precision

`--precision tf32|fp32|fp64` sets the floating-point precision of MLIP
inference. `fp32` is IEEE single precision and `fp64` double precision on every
backend. `tf32` keeps tensors in float32 but runs matrix multiplications in TF32
on NVIDIA GPUs (Ampere or newer; for UMA, see [Notes](#notes)): faster, and
less precise. MACE and
AIMNet2 have no TF32 mode, so `tf32` stops with an error; AIMNet2 has no
precision setting, so `fp32` changes nothing. In `all`, `--precision-post` sets
the precision of TS optimization, IRC, the endpoint optimizations and freq;
unset, they use `--precision`.

When `--precision` is not given, UMA and AIMNet2 run in fp32 and ORB and MACE in fp64.

Which value to choose depends on the purpose:

| Purpose | Recommended | Why |
| --- | --- | --- |
| Routine run | Leave unset | Keeps the defaults above: UMA/AIMNet2 fp32, ORB/MACE fp64. |
| Speed screening | `--precision tf32` (UMA, ORB) or `fp32` (ORB, MACE) only when needed | Both lower the precision (see [Notes](#notes)). |
| Final TS/Hessian | Leave unset; with UMA, compare `--precision fp64` when n_imag ≥ 2 ([tsopt](tsopt.md#wrong-imaginary-mode-count-after-optimization)) | Whatever the precision, check n_imag from the final Hessian of `tsopt` and confirm with IRC and the endpoint optimizations that the TS connects the intended R and P. |

Enable fp64 with:

```bash
pdb2reaction tsopt -i ts.pdb -q 0 --precision fp64 ...
pdb2reaction freq -i opt.pdb -q 0 --precision fp64 ...
pdb2reaction irc -i ts.pdb -q 0 --precision fp64 ...
```

Or via YAML config:

```yaml
calc:
 precision: fp64
```

## Determinism and reproducibility

`--deterministic` makes repeated runs with the same input give the same result
on the same software and GPU. Without it, two GPU runs with identical inputs can
differ in the last digits.

`--deterministic` turns on PyTorch's
deterministic algorithms (`torch.use_deterministic_algorithms`) and replaces one
PyTorch operation that has no deterministic GPU version. It does not control DFT
calculations, a custom ASE calculator, or third-party GPU code outside PyTorch.

```bash
pdb2reaction opt -i input.pdb -q 0 --deterministic
pdb2reaction all -i r.pdb p.pdb -q -1 --tsopt --deterministic
```

- It applies to the whole process: set on `all`, it covers every MLIP stage that
  `all` runs, so you do not pass it per stage.
- It is slower: the deterministic GPU operations have lower throughput. Use it
  only when you need repeated runs to match.
- It stops with an error when PyTorch has no deterministic version of an
  operation in the run, instead of silently giving non-reproducible output.

| Backend | `--deterministic` |
|---|---|
| `uma` | Requires `--uma-workers 1` |
| `orb` / `mace` | PyTorch's deterministic mode is turned on; check that two runs match for the installed backend version |
| `aimnet2` | **Not supported**: the run stops with an error (see [Notes](#notes)) |
| `custom` | Up to the user-supplied ASE calculator; the flag cannot guarantee it |

## Workers and Hessian mode

`--uma-workers N` (default 1) runs N parallel UMA predictors (this needs
`pip install "fairchem-core[ray]"`), and `--uma-workers-per-node` (default 1) sets
how many of them run on each node. Both flags exist on
`opt`, `tsopt`, `freq`, `irc`, `sp`, `all`, `path-opt`, `path-search`, `scan`,
`scan2d`, and `scan3d`. ORB, MACE, and AIMNet2 ignore them with a warning. Whether more workers
shorten a run is covered in [HPC example › Walltime budgeting](hpc-example.md#walltime-budgeting).

(hessian-evaluation)=
### Hessian evaluation mode

`--hessian-calc-mode` chooses how the Hessian is computed. `FiniteDifference` (default) takes central differences of the forces;
`Analytical` uses second-order autograd on the selected device. UMA, ORB, MACE,
AIMNet2, and DFT can compute analytical Hessians, while a custom calculator
supports only `FiniteDifference`.

On a GPU, UMA and supported ORB versions evaluate finite-difference displacements in batches. The batch size depends on free GPU memory. With `--deterministic`, the budget is 80% of total GPU memory minus the memory already reserved by the process before the Hessian. If a batch runs out of memory, its size is reduced and `--deterministic` warns that the Hessian columns may be grouped differently between runs. CPU runs, multi-worker UMA, UMA `tf32`, and single-atom UMA runs evaluate displacements one at a time.

UMA and ORB models are compiled only with `--compile` or `calc.compile_model: true`. With compilation, the first evaluation takes longer and subsequent ones run faster. Analytical Hessians and single-worker UMA `tf32` use uncompiled models. On a CPU without a C++ compiler, `--compile` stops with setup instructions.

## Solvent corrections

For MLIP backends, `--solvent NAME` adds an implicit-solvent correction. xTB ALPB is the default when a solvent is supplied. AnySolv, a machine-learning solvation model reported to be fast and accurate, is also available. The MoE model requires a separate access request and setup. `--solvent none` (the default) disables the correction. `aimnet2-pd` already includes THF, so `--solvent` with it is an error. The DFT backend and the `dft` command use native PySCF PCM/SMD.

### xTB solvent correction

For MLIP backends, `--solvent NAME` adds the xTB solvation energy
`E_xTB(solvent) - E_xTB(vacuum)` to the MLIP surface, mainly for small molecules
in solution. The default `--solvent-model alpb` also adds the corresponding
force and Hessian corrections. `cpcmx` supports energy-only calls, such as
energy evaluation in `trj2fig`. Commands that require forces or a Hessian,
including `sp`, reject `cpcmx`. `--solvent-xtb-cmd` passes the xTB command
with extra arguments, for example `'xtb --etemp 1000'` when the xTB
self-consistent charge (SCC) iterations do not converge.
xTB is not installed with `pdb2reaction`; install it with `conda install -c conda-forge xtb`.

Each correction runs xTB twice (in solvent and in vacuum), so about 200–300
atoms is a practical maximum rather than a hard limit; benchmark the actual
system and hardware. The option models a named bulk solvent, so on an enzyme
cluster use it only when that environment is justified.

### AnySolv

`--solvent water --solvent-model anysolv` adds the solvation energy and force correction predicted by AnySolv to the MLIP. Ordinary calculations and DMF use the same correction. The correction Hessian is computed by finite differences of the forces.

Two models are available: `compact`, bundled with the AnySolv library, and `MoE`, whose weights must be obtained separately from Hugging Face. MoE is recommended for accuracy-sensitive reaction calculations, especially reactions involving charge separation.

The compact model achieves accuracy close to MoE for solvation energies and partition coefficients, while overstabilization of products has been reported in reactions involving charge separation.

See the [paper](https://arxiv.org/abs/2610.17226) and [official repository](https://github.com/Ant-on-knee/anysolv) for details.

The MoE weights must be obtained separately. Request access and accept the FAIR Chemistry License on the [AnySolv model page](https://huggingface.co/antonknee/anysolv). Once access is available, authenticate and download the checkpoint:

```bash
pip install 'pdb2reaction[anysolv]' huggingface_hub
hf auth login
hf download antonknee/anysolv model_moe.pt --local-dir ./anysolv-weights
```

Set the absolute path to the downloaded weights in YAML:

```yaml
calc:
  solvent: water
  solvent_model: anysolv
  anysolv_checkpoint: /absolute/path/to/anysolv-weights/model_moe.pt
```

Without a checkpoint setting, the bundled `model_compact` is used.

## DFT backend

`sp`, `opt`, `tsopt`, `irc`, `freq`, `scan`, `scan2d`, `scan3d`, `path-opt`,
`path-search`, and `all` accept `-b dft --func-basis FUNCTIONAL/BASIS
--dft-engine gpu|cpu` (defaults `wb97m-v/def2-svp` and `gpu`), which computes
every energy and force with PySCF/GPU4PySCF. The separate `pdb2reaction dft`
command gives single points with population analysis. Low-memory mode, CPU
threads and host RAM, and SCF checkpoints are described in
[Validate the MLIP TS structure with DFT](dft-backend.md).

(backends-custom-calculator)=
## Custom backend — bring your own ASE Calculator (`--calc-file`)

Beyond the built-in MLIP backends, any [ASE](https://wiki.fysik.dtu.dk/ase/)
Calculator can be supplied at run time with `--calc-file`, without modifying
pdb2reaction. This couples the pipeline to GFN-xTB (via `tblite` / `xtb-python`),
DFTB+, ORCA, Psi4, or any ASE-compatible engine — the boundary is the standard
ASE Calculator interface (energy in eV, forces in eV/Å).

Write a Python file exposing a `get_calculator` factory that returns an ASE
Calculator:

```python
# my_calc.py  (minimal illustrative example)
from ase.calculators.emt import EMT

def get_calculator(charge=0, spin=1, device="auto", **kwargs):
    return EMT()
```

Swap `EMT()` for the engine you want — e.g. `tblite.ase.TBLite(...)` for
GFN-xTB, the DFTB+ ASE calculator, or `ase.calculators.orca.ORCA(...)`. Then
pass the file to a stage or to `all`; it selects the `custom` backend and
overrides `--backend`:

```bash
pdb2reaction sp     -i model.xyz --calc-file my_calc.py -q 0 -m 1
pdb2reaction opt    -i model.xyz --calc-file my_calc.py -q 0 -m 1
pdb2reaction tsopt  -i ts.xyz    --calc-file my_calc.py -q 0 -m 1
pdb2reaction freq   -i ts.xyz    --calc-file my_calc.py -q 0 -m 1
pdb2reaction all    -i R.pdb P.pdb -c 'A:LIG' --calc-file my_calc.py -q 0 -m 1
```

- The factory receives `charge`, `spin` (the multiplicity, also passed as `mult` / `multiplicity`),
  and `device` when its signature accepts them, or
  unconditionally if it declares `**kwargs`, so engines that need the total
  charge (e.g. xTB) can be configured. Use a different factory name with
  `--calc-file-func-name NAME`; a Calculator instance assigned to that name is
  also accepted.
- Hessians are computed by finite differences of the forces, so `freq` and
  `tsopt --opt-mode hess` work with any engine. `--freeze-links` /
  `--freeze-atoms` are honored as usual.
- Available on `all`, `sp`, `opt`, `tsopt`, `freq`, `irc`, `scan` / `scan2d` /
  `scan3d`, `path-opt`, and `path-search`. `all` passes the same factory to every stage that uses a calculator. For a
  permanent, installable backend with its own `--backend` name, see
  [For developers](#for-developers).

### Gaussian 16 and ORCA

[`examples/calc_file/`](https://github.com/t-0hmura/pdb2reaction/tree/main/examples/calc_file)
has `g16_calc.py` for Gaussian 16 and `orca_calc.py` for ORCA. Both read their
settings from environment variables, so you can use them without editing. The
charge and multiplicity come from `-q` and `-m`. One program run returns both the
energy and the forces (Gaussian `force`, ORCA `EnGrad`). Every calculator writes
its files to a separate subdirectory of the work directory.

| Setting | `g16_calc.py` | `orca_calc.py` |
|---|---|---|
| Program | `G16_COMMAND` (`g16`) | `ORCA_COMMAND` (full path of `orca` on `PATH`) |
| Method, basis, and other keywords | `G16_ROUTE` (`B3LYP/def2SVP EmpiricalDispersion=GD3BJ`) | `ORCA_SIMPLE_INPUT` (`B3LYP D3BJ def2-SVP`; `EnGrad` is added) |
| CPU cores | `G16_NPROCS` (`4`) | `ORCA_NPROCS` (`4`) |
| Memory | `G16_MEM` (`8GB` in total) | `ORCA_MAXCORE` (`2000` MB per core) |
| Work directory | `G16_WORKDIR` (`g16_runs`) | `ORCA_WORKDIR` (`orca_runs`) |

Defaults are in parentheses. Set up Gaussian as for a normal `g16` run
(`g16root`, `GAUSS_SCRDIR`). For example, to optimize a structure with Gaussian 16
on 16 cores:

```bash
export G16_ROUTE="wB97XD/def2SVP" G16_NPROCS=16 G16_MEM=32GB
pdb2reaction opt -i model.xyz --calc-file g16_calc.py -q 0 -m 1
```

For ORCA, set the `ORCA_` variables and pass `--calc-file orca_calc.py`.

## Python API

### Quick start

```python
import numpy as np
from pdb2reaction.backends.uma import UMACalculator

# Example: a neutral singlet diatomic on GPU when available
calc = UMACalculator(charge=0, spin=1, model="uma-s-1p2p1", device="auto")

# UMACalculator expects coordinates in Bohr (shape: [n_atoms, 3])
coords_bohr = np.array([
 [0.0, 0.0, 0.0],
 [2.2, 0.0, 0.0], # ~1.16 Å
])

symbols = ["C", "O"]

# NOTE: These methods return dicts; extract values with the appropriate key
energy_h = calc.get_energy(symbols, coords_bohr)["energy"] # float (hartree)
forces_h_bohr = calc.get_forces(symbols, coords_bohr)["forces"] # ndarray (hartree/bohr)
hessian_h_bohr2 = calc.get_hessian(symbols, coords_bohr)["hessian"] # torch.Tensor (hartree/bohr²)
```

- Coordinates are supplied in **bohr**; the wrapper converts to Angstrom for UMA
  and converts energies/derivatives back to hartree / hartree bohr⁻¹ /
  hartree bohr⁻².
- `device="auto"` selects CUDA when it is available, otherwise CPU.
- Attach the calculator to a geometry object of `pysisyphus` (the bundled
  optimization library) or call it directly as above.

### Calculator factory

The `backends` module provides a factory for creating MLIP calculators
programmatically:

```python
from pdb2reaction.backends import create_calculator, create_ase_calculator
```

| Function | Description |
|----------|-------------|
| `create_calculator(backend="uma", **kwargs)` | Create a pysisyphus-compatible MLIP calculator. Accepted kwargs are backend-specific; keys the selected backend does not accept are dropped. |
| `create_ase_calculator(backend="uma", **kwargs)` | Create an ASE-compatible calculator. Accepted kwargs are backend-specific, and unsupported keys are dropped without a warning. The UMA/ORB/MACE calculators read charge and spin for each frame from `atoms.info`; AIMNet2 takes `charge`/`spin` as constructor arguments instead. |

```python
from pdb2reaction.backends import create_calculator

# UMA calculator with analytical Hessians
calc = create_calculator(
    backend="uma",
    charge=0,
    spin=1,
    device="auto",
    hessian_calc_mode="Analytical",
)

```

The returned calculator has the same interface and units as `UMACalculator`
above. Frozen atoms get zero forces, and the Hessian is either the
block of the movable atoms (`return_partial_hessian=True`) or the full matrix
with the frozen rows and columns set to zero.

(configuration-reference)=
### Configuration reference

Common calculator keywords, which are also the keys of the YAML `calc` section.
All `calc` keys, including the xTB
solvent keys, are listed in [YAML Reference › calc](yaml-reference.md#calc).

| Option | Description | Default |
| --- | --- | --- |
| `backend` | MLIP backend engine. | `"uma"` |
| `charge` | Total system charge; used only when written in YAML, and `-q`/`-l` override it. | none |
| `spin` | Spin multiplicity (2S+1). | `1` |
| `model` | Model of the selected backend (`--backend-model`). If left at the UMA default, ORB / MACE / AIMNet2 use `orbmol-v2` / `MACE-OMOL-0` / `aimnet2`. | `"uma-s-1p2p1"` |
| `precision` | MLIP numerical precision (`"tf32"`, `"fp32"` or `"fp64"`); `"auto"` gives fp32 for UMA/AIMNet2 and fp64 for ORB/MACE. | `"auto"` |
| `task_name` | Task tag recorded in UMA batches. | `"omol"` |
| `device` | "cuda", "cpu", or automatic selection. | `"auto"` |
| `workers` / `workers_per_node` | Parallel UMA predictors (UMA backend; ORB / MACE / AIMNet2 ignore them with a warning). | `1` / `1` |
| `uma_inference_settings` | Optional dict overriding fields of `fairchem.core`'s `InferenceSettings` for UMA. | _None_ |
| `uma_overrides` | Optional dict passed as `overrides` to UMA `get_predict_unit` / `load_predict_unit`. | _None_ |
| `freeze_atoms` | List of 0-based atom indices for the direct Python API (CLI/YAML are 1-based). | _None_ |
| `hessian_calc_mode` | "Analytical" or "FiniteDifference" for Hessian evaluation. | `"FiniteDifference"` |
| `return_partial_hessian` | Return the Hessian of the movable atoms only instead of the full matrix. | `True` |
| `hessian_double` | Assemble and return the Hessian in float64 precision. | `True` |
| `out_hess_torch` | Return Hessians as `torch.Tensor` objects. | `True` |
| `print_timing` | Print Hessian computation timing breakdown. | `True` |
| `print_vram` | Print CUDA VRAM usage during Hessian evaluation (UMA backend only). | `True` |

## For developers

### Backend dispatcher pattern

```python
from pdb2reaction.backends import create_calculator, create_ase_calculator

calc = create_calculator(
 backend="uma", # one of: "uma", "orb", "mace", "aimnet2", "auto"
 charge=0, spin=1,
 device="cuda", workers=1,
 model="uma-s-1p2p1",
)
# calc is a pysisyphus-compatible MLIPCalculator.

# ASE-based stages (e.g. DMF path optimization) use the ASE factory:
ase_calc = create_ase_calculator(backend="uma", model="uma-s-1p2p1", device="cuda")
```

pysisyphus-based geometry and path stages use `create_calculator(...)`;
ASE-based stages such as Direct Max Flux (DMF) use `create_ase_calculator(...)`.
`backend="auto"` tries UMA, ORB, MACE, and AIMNet2 in that order and uses the
first one that imports; YAML `calc.backend: auto` does the same, while `-b`
does not take `auto`.

### File map

| file | role |
|------|------|
| `pdb2reaction/backends/__init__.py` | `BACKEND_REGISTRY` dict + `create_calculator()` / `create_ase_calculator()` factories + `resolve_backend('auto')` UMA-first fallback |
| `pdb2reaction/backends/base.py` | `MLIPCalculator(pysisyphus.calculators.Calculator)` base class: frozen-atom handling, finite-difference Hessian assembly, unit conversion, and the error type for backend failures |
| `pdb2reaction/backends/uma.py` | UMA (Meta FAIR fairchem-core) — autograd Hessian path |
| `pdb2reaction/backends/orb.py` | Orb (Orbital Materials) — precision / compile_model |
| `pdb2reaction/backends/mace.py` | MACE — default_dtype |
| `pdb2reaction/backends/aimnet2.py` | AIMNet2 — charge-aware |
| `pdb2reaction/backends/pyscf_dft.py` | PySCF/GPU4PySCF DFT/HF calculator that reuses the SCF state between steps, caches results for identical coordinates, and writes optional SCF checkpoints |

To add a built-in backend with its own `--backend` name, follow recipe 3.2
"Add an MLIP backend" in
[CONTRIBUTING](https://github.com/t-0hmura/pdb2reaction/blob/main/CONTRIBUTING.md).

## Notes

- `--precision tf32`, and `--precision fp32` on ORB or MACE, are for screening
  only: expect noisier finite-difference Hessians and check n_imag before you use
  the result.
- With UMA and one worker, `--precision tf32` runs FAIR-Chem's UMA Nitro. In
  fairchem-core 2.27, Nitro runs only `uma-s-1p2p1` and its fine-tunes, such as
  `uma-s-1p2p1-ft-d4rev`, on A100, H100, H200, GB200 and GB300 GPUs; anything else stops with an error. FAIR-Chem logs
  `Running in a reduced-precision mode` for every tf32 run on a GPU.
- AIMNet2 supports neither `--precision fp64` nor `--deterministic`; both stop
  the run with an error.

(workers-analytical-error)=
- With UMA, `--uma-workers` above 1 cannot be combined with
  `--hessian-calc-mode Analytical`: the run stops with an error because the
  parallel predictor has no autograd model. Use `--uma-workers 1` for an
  analytical Hessian, or `FiniteDifference` with several workers.
- For CI jobs or the Python API `create_calculator`, the environment variable `PDB2REACTION_STRICT_DETERMINISTIC=1` turns on the same mode as `--deterministic`.
- On GeForce GPUs (RTX 3090, 4080, 5080 and similar), double precision runs far
  slower than single precision, so `--precision fp64`, `--precision-post fp64`,
  and the fp64 default of ORB and MACE can make finite-difference Hessians tens
  of times slower. On these GPUs, keep the UMA default (fp32), or run fp64 on a
  data-center GPU such as A100, H100, GH200 or GB200.

## See Also

- [Architecture](architecture.md) — directory map and dependency direction.
- [HPC example](hpc-example.md) — PBS + Open MPI + Ray template for scaling `workers` / `workers_per_node` across nodes.
- [Validate the MLIP TS structure with DFT](dft-backend.md) — DFT settings, memory, and checkpoints.
- [Troubleshooting](troubleshooting.md) — detailed troubleshooting guide.
- [opt](opt.md), [path-opt](path-opt.md), [all](all.md) — commands that run on the selected backend.
