---
name: pdb2reaction-hpc
description: PBS (Torque / PBSPro) and SLURM submission for pdb2reaction — preamble templates with placeholders, walltime budgeting, CPU vs GPU choice, job monitoring, and the dynamic-dispatch (flock + pbsdsh) recipe in `dynamic-dispatch.md`. TRIGGER on cluster submission / `qsub` / `sbatch` / walltime / preamble / multi-job dispatch / multiple predictor worker questions. SKIP for local single-machine runs, install setup, or output parsing.
---

# pdb2reaction HPC

## Purpose

Submit `pdb2reaction` as a PBS / SLURM job with 1 node / 1 GPU.
Fill the placeholders from [`pdb2reaction-install/backends.md`](../pdb2reaction-install/backends.md#probe-the-compute-environment).

## PBS preamble templates

Torque and PBSPro resource syntax is not interchangeable. Select the syntax
shown by working jobs or `man qsub` on the target cluster; do not put both forms
in one script.

### Torque-style resources

```bash
#!/usr/bin/env bash
#PBS -N <jobname>
#PBS -q <YOUR_QUEUE>
#PBS -l nodes=1:ppn=<NCPU>:gpus=<NGPU>,mem=<MEM>GB,walltime=<HH:MM:SS>
#PBS -j oe
# Leave -o unset so PBS uses its job-ID-qualified default output name.

set -euo pipefail
cd "${PBS_O_WORKDIR}"

# UMA on a GPU compiles code at run time for speed, so it needs gcc and CUDA
# (on a CPU, --compile needs g++). Load the site's modules, or install both in
# the env with: conda install -c conda-forge -y cuda-nvcc
module load gcc <CUDA_MODULE>
# - <OPENMPI_MODULE>: only for multi-node Ray (`workers > 1`); omit on
#   single-node jobs.
# Replace every placeholder used by the selected runtime.
# module load <OPENMPI_MODULE>     # only for the site's external multi-node Ray setup

# Conda env (<YOUR_ENV> from the environment probe in pdb2reaction-install).
# set +u: conda's activate scripts (for example cuda-nvcc) read unset variables.
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate <YOUR_ENV>
set -u

# Fail-closed GPU preflight before the long job. For an intentionally CPU-only
# template, remove these two checks together with the GPU resource request.
which pdb2reaction
pdb2reaction --version
python -c "import sys, torch; ok=torch.cuda.is_available(); print('cuda:', ok, 'device:', torch.cuda.get_device_name(0) if ok else 'unavailable'); sys.exit(0 if ok else 2)"
nvidia-smi -L

# Optional: torch CUDA tuning
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

RUN_ID=${PBS_JOBID:-manual_$(date +%Y%m%dT%H%M%S)_$$}
RUN_ID=${RUN_ID//[^A-Za-z0-9_.-]/_}
pdb2reaction all -i 1.R.pdb 3.P.pdb \
    -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' \
    --tsopt --thermo \
    --out-dir result_all > "pdb2reaction.${RUN_ID}.log" 2>&1
```

### PBSPro-style resources

Use the same body as above, but replace the Torque resource line with:

```bash
#PBS -l select=1:ncpus=<NCPU>:ngpus=<NGPU>:mem=<MEM>gb
#PBS -l walltime=<HH:MM:SS>
```

## SLURM preamble template

```bash
#!/usr/bin/env bash
#SBATCH --job-name=<jobname>
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=<NCPU>
#SBATCH --gres=gpu:<NGPU>
#SBATCH --mem=<MEM>G
#SBATCH --time=<HH:MM:SS>
#SBATCH --output=%x.%j.out
set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
# UMA on a GPU compiles code at run time for speed, so it needs gcc and CUDA
# (on a CPU, --compile needs g++). Load the site's modules, or install both in
# the env with: conda install -c conda-forge -y cuda-nvcc
module load gcc <CUDA_MODULE>
# module load <OPENMPI_MODULE>     # only for the site's external multi-node Ray setup
set +u    # conda's activate scripts read unset variables
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate <YOUR_ENV>
set -u

# Fail-closed GPU preflight. Remove only for an explicitly CPU-only template.
which pdb2reaction
pdb2reaction --version
python -c "import sys, torch; ok=torch.cuda.is_available(); print('cuda:', ok, 'device:', torch.cuda.get_device_name(0) if ok else 'unavailable'); sys.exit(0 if ok else 2)"
nvidia-smi -L

export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

pdb2reaction all -i 1.R.pdb 3.P.pdb \
    -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' \
    --tsopt --thermo \
    --out-dir result_all
```

## Walltime budgeting

Do not infer a production walltime from atom count alone. Optimizer
convergence, backend/model, Hessian mode, path segmentation, and hardware
dominate. Use the stages below to construct a measured budget:

| Stage | Pilot measurement | Scaling risk |
|---|---|---|
| `extract` | Run once locally/login node if site policy allows | Mostly file parsing; usually minor |
| `path-search` / `path-opt` | Pilot one representative segment | Path nodes × cycles × recursive segment count; convergence is nonlinear |
| `tsopt` | Pilot the chosen optimizer on one candidate | Hessian builds/rebuilds and recovery branches dominate |
| `irc` | Pilot both directions | Each direction has its own cycle cap and may stop differently |
| `freq` | Time one Hessian with the production mode | Dense matrix memory grows quadratically with active degrees of freedom |
| `dft` (GPU) | Run one representative single point | Basis, functional, grid, elements, and VRAM dominate |
| `dft` (CPU) | Benchmark one representative structure | Cost depends on basis, functional, grid, elements, and CPU hardware |

GPU DFT single points grow steeply with size: for `wb97m-v/def2-svp` on a
16 GB consumer GPU, a 63-atom cluster took about 8 min and an 87-atom cluster
about 18 min, roughly the 2.4–2.6 power of the atom count. Clusters of several
hundred atoms need a GPU with strong FP64 throughput and 24 GB or more; time
one structure on the production GPU and extrapolate before a batch. The first
SCF of each run converges on a coarse grid first (`--scf-stepwise-grid`, on by
default), which made it 1.4–1.9 times faster from about 60 atoms up; small
systems can be slightly slower, so `--no-scf-stepwise-grid` turns it off.

Sum the measured stage costs for the expected number of segments, then add
recovery/retry headroom. Do not assume UMA walltime falls inversely with
`--uma-workers`: geometry optimization has sequential work and worker overhead.
For many segments, fan out independent work (parallel `seg_NN/` jobs or the
`dynamic-dispatch.md` recipe) within site policy.

On GeForce GPUs, fp64 (`--precision fp64`, `--precision-post fp64`, the
ORB/MACE default) makes tsopt, irc and freq tens of times slower; budget
walltime for it, or use the UMA default (fp32) or a data-center GPU.

## CPU vs GPU choice

| Workload | CPU | GPU |
|---|---|---|
| MLIP inference (any backend) | Supported but often substantially slower; benchmark the actual model/system | Recommended for production-scale workloads |
| `pdb2reaction dft` | Supported with `--dft-engine cpu`; pilot actual method/system | GPU recommended when the GPU4PySCF stack supports the requested calculation |
| Analytical Hessian (supported built-in backend) | Can avoid GPU memory pressure but may be impractical | Autograd can use the accelerator, but speed and peak memory are backend/model/system dependent; pilot it |

Check [`pdb2reaction-install/backends.md`](../pdb2reaction-install/backends.md#dft-pyscf-gpu4pyscf) for `--dft-engine gpu` / `cpu`
specifics. On aarch64 the packaged extra provides CPU PySCF; only a separately
source-built and locally validated GPU4PySCF environment can enable GPU DFT.

## Monitoring and control

PBS:

```bash
qstat -u "$USER"                 # state: Q (queued), R (running), C (complete)
qstat -f <jobid>                 # full job info
qdel <jobid>                     # only after the verification below
```

SLURM:

```bash
squeue -u "$USER"
scontrol show job <jobid>
scancel <jobid>                  # only after the verification below
```

Before cancellation, inspect the exact job ID and verify its owner, job name,
cluster/server, and submitted command or working directory in `qstat -f` /
`scontrol show job`. Scheduler authorization differs by site and administrator
accounts may be able to cancel other users' jobs; ownership is not a substitute
for this check. Never cancel by a guessed ID or broad name match.

## Before and after submitting

- Run one real job of the batch first and read its log; submit the rest only after it passes.
- Check the resolved settings without computing: `pdb2reaction all ... --show-config --dry-run` prints the merged configuration (backend, DFT engine, charge) and exits; `path-search` and `sp` print it too.
- Before `qsub` / `sbatch`, check that no job with the same name is queued; afterwards, confirm that exactly one was created.
- Judge success from what the job wrote, not from the job leaving the queue. Write the exit code to a file from the job script (`trap 'echo "rc=$?" > "$PBS_O_WORKDIR/$PBS_JOBID.exit"' EXIT`; on SLURM, `$SLURM_SUBMIT_DIR/$SLURM_JOB_ID.exit`) and set no second EXIT trap after it. A walltime kill skips the trap, so with no exit file, read the scheduler history (`qstat -x -f <jobid>` on PBSPro, `sacct -j <jobid>` on SLURM).
- Keep heavy I/O and per-job environments on node-local scratch (`$TMPDIR`, or `/var/tmp/$PBS_JOBID`). Stop when the job ID is empty, and remove only that job's directory at the end.
- Throttle large copies to a shared file system (`rsync --bwlimit=...`); many concurrent writes can fail with I/O errors on some NFS servers.

## Failed jobs / restart

After a process stops during post-processing, repeat the original command with
`--resume` and the same persistent `--out-dir`.

For a completed MEP with failed segment post-processing, repeat the original
`all` command against the persistent `--out-dir` and add
`--resume-segment N`. Keep the original inputs, extraction, path, and
calculator settings; post-processing settings may change, except
`--precision-post` (resume from segment 1 to change it). If the MEP itself
did not complete, restart the path calculation from its endpoint structures.

## Parallel job submission patterns

### Fan-out (one job per task)

```bash
shopt -s nullglob
tasks=(seg_*.pdb)
(( ${#tasks[@]} > 0 )) || { echo "No seg_*.pdb inputs; submitting nothing." >&2; exit 2; }
MAX_SUBMIT=${MAX_SUBMIT:-100}
(( ${#tasks[@]} <= MAX_SUBMIT )) || {
    echo "Refusing ${#tasks[@]} submissions (MAX_SUBMIT=$MAX_SUBMIT)." >&2
    exit 2
}
for ts in "${tasks[@]}"; do
    if jobid=$(qsub -v TS="$ts" "<YOUR_JOB_SCRIPT>"); then
        echo "submitted $ts as $jobid"
    else
        echo "qsub failed for $ts; stopping fan-out." >&2
        exit 2
    fi
done
```

Each `qsub` produces an independent PBS job; the scheduler load-balances
them. `<YOUR_JOB_SCRIPT>` is your own job script; it reads the input file from
`$TS`. For a larger collection, use a site-supported throttled job array or
the bounded dynamic-dispatch recipe below instead of an unbounded submit loop.

### Dynamic dispatch (one job, N nodes pull tasks)

When you have many short tasks and want to amortize the queue wait,
use the flock + pbsdsh pattern documented in `dynamic-dispatch.md`. One
qsub reserves N nodes, and each node runs a worker that pulls tasks from a
shared list through a file-lock-protected counter.

## UMA predictor workers

Most subcommands that touch geometry expose `--uma-workers` and
`--uma-workers-per-node`, which spin up a Ray cluster of UMA predictor
workers (`--uma-workers` of 2 or more needs `pip install "fairchem-core[ray]"`).
**Two important caveats:**

1. The `workers` / `workers_per_node` flags apply only to the UMA backend.
   ORB / MACE / AIMNet2 ignore them and emit a UserWarning when either is not 1.
2. With UMA, `workers > 1` plus an explicit
   `hessian_calc_mode=Analytical` request raises `BackendError` rather than changing the requested method; use
   `FiniteDifference` (the default) or drop to `workers = 1`.
   See the [Notes in MLIP Backends](../../docs/backends.md#notes).

The full PBS + OpenMPI + Ray bootstrap is in
`docs/hpc-example.md`; the schematic in this skill is single-node only.

## Useful environment variables

| Variable | Purpose |
|---|---|
| `PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True` | Reduce torch memory fragmentation |
| `CUDA_VISIBLE_DEVICES` | Normally leave the scheduler-provided mapping unchanged. Set it manually only outside scheduler isolation or as part of a tested worker-launch scheme; device indices inside a job are local to that mapping. |
| `OMP_NUM_THREADS=<NCPU>` | Limit OpenMP threads (avoid oversubscription) |
| `CUPY_CACHE_DIR`, `CUDA_CACHE_PATH` | Put the CuPy and CUDA kernel caches in a work directory when the home directory has a file-count quota |
| `MKL_NUM_THREADS=<NCPU>` | Intel MKL thread cap |
| `LD_LIBRARY_PATH` | Leave unchanged for prebuilt wheels unless a diagnosed site-specific module/build requires it; see [`backends.md`](../pdb2reaction-install/backends.md#cuda-and-pytorch) |

## ssh-based remote submission

Generally avoided (depends on per-user ssh config). If your cluster requires `ssh <login> qsub`,
add that as a wrapper around the PBS / SLURM command above; do **not**
embed it inside the skill template.

## See also

- `dynamic-dispatch.md` — flock + pbsdsh template for many short tasks.
- [`pdb2reaction-install/backends.md`](../pdb2reaction-install/backends.md#probe-the-compute-environment) — discover queue / module / env
  values for the placeholders above.
- [`pdb2reaction-install/backends.md`](../pdb2reaction-install/backends.md#cuda-and-pytorch) — driver / torch CUDA
  pairing.
- [`pdb2reaction-cli/all.md`](../pdb2reaction-cli/all.md) — the typical workload submitted to HPC.
