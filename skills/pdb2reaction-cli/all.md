# `pdb2reaction all`

`all` runs extraction (with `-c`), the MEP search or a staged scan, and, when
asked, TS optimization, IRC, frequencies, and DFT in one command. It succeeded
when the console prints `[Imaginary modes] n=1 (...)` for each TS and
`Scientific status: success` under the last `====== Pipeline summary ======`.

## When to use

Use `all` when one job should produce R, TS, P (and IM) structures and barrier
candidates for one or more path segments. The MEP stage runs single-pass
`path-opt` by default; `--refine-path` runs the recursive `path-search`
instead. Frequency and IRC checks decide which candidates are validated
elementary steps. To inspect each stage before the next, run the stages one by
one ([overview](../pdb2reaction-overview/SKILL.md#run-stage-by-stage-and-judge-each-stage)).

## Pick the mode

| Input | Mode (`Pipeline mode` in `summary.log`) | Page |
|---|---|---|
| Two or more structures in reaction order | Endpoint mode (`MEP`) | [all-endpoint-mep.md](all-endpoint-mep.md) |
| One structure with `-s` | Scan-list mode (`Scan`) | [all-scan-list.md](all-scan-list.md) |
| One structure with `--tsopt` and no `-s` | TS-only mode (`TS-only`) | [all-ts-only.md](all-ts-only.md) |

One structure without `-s` or `--tsopt` stops with `BadParameter` ("Provide at
least two structures with -i/--input in reaction order, or use a single
structure with --scan-lists, or a single structure with --tsopt."). `-s` with
two or more structures also stops with an error. One structure with both `-s`
and `--tsopt` runs Scan-list mode.

## Minimal run

```bash
pdb2reaction all -i <inputs> [-c <centers>] [-l 'RES:Q,...'] [-s '...'] \
    [--tsopt] [--thermo] [--dft] [-b uma|orb|mace|aimnet2|dft] [-o result_all/]
```

Add `--dry-run` first to check the inputs, the charge, and the planned stages
without a calculation. Each mode page has a complete command.

## Judge success

- **Console**: `[Imaginary modes] n=1 (...)` per TS, and `Scientific status: success` under the last `====== Pipeline summary ======`. `[time] Elapsed` only marks the end of the run.
- **`summary.json`**: `scientific_status` is `success`, `partial`, or `failed`, with `scientific_status_reasons`. With `--tsopt`, final TS and endpoint convergence supersede preliminary MEP and preoptimization convergence. Without `--tsopt`, check MEP convergence. Required results must be present. IRC convergence is diagnostic. A TS with n_imag ≥ 2 gives `partial`; n_imag = 0 stops that segment before IRC.
- **TS**: a successful TS optimization gives one imaginary mode along the reaction coordinate. Read `post_segments[].tsopt.n_imaginary_modes` and `.imaginary_frequencies_cm`, and play `segments/seg_NN/ts/vib/imag_*_trj.xyz` to see that the mode moves the bonds that form or break.
- **Endpoints**: whether they are the intended R and P is for you to check. Compare `segments/seg_NN/seg_NN_reactant.*` and `seg_NN_product.*` with the intended states, and in Endpoint and Scan-list modes read `endpoint_opt.connectivity_validated` ([Per-segment keys](../pdb2reaction-overview/outputs.md#per-segment-keys)). Even if the IRC does not converge, the result is usable when the endpoint optimizations reach the intended R and P.
- **Barriers**: `segments[].barrier_kcal` is the barrier on the MEP before TS optimization (TS − R in TS-only mode). After `--tsopt`, read `post_segments[].mlip.barrier_kcal`; `gibbs_mlip` (`--thermo`), `dft` (`--dft`), and `gibbs_dft_mlip` (both) carry the same keys. `rate_limiting_step` is the highest local barrier at the highest-level method available for every segment, not a microkinetic assignment.

```python
import json
d = json.load(open("result_all/summary.json"))
print(d["execution_status"], d["scientific_status"], d.get("scientific_status_reasons"))
print(d["charge"], d["spin"], d.get("rate_limiting_step"))
for seg in d["segments"]:
    print(seg["index"], seg["kind"], seg.get("barrier_kcal"), seg.get("delta_kcal"))
for post in d.get("post_segments", []):   # match to segments by "index"
    print(post["index"], post.get("tsopt", {}).get("n_imaginary_modes"))
```

`segments` holds the MEP records; requested post-processing is in
`post_segments`. Match the two by `index`: list positions differ when a segment
was skipped or `segments` has a `kind` other than `"seg"`. Key details:
[outputs](../pdb2reaction-overview/outputs.md#per-segment-keys).

## Resume

After a process stops, repeat the original command with the same `--out-dir` and add
`--resume`. Finished segments are kept; the first unfinished segment restarts from its saved HEI.

Repeat the original command with the same inputs, extraction, path, and
calculator options and the same `--out-dir`, add `--resume-segment N`, and
change only post-processing options (for example `--tsopt-max-cycles`, but not
`--precision-post`; to change it, resume from segment 1). The
saved MEP is checked, earlier segments are kept, and segment N onward, the
summary, and the diagrams are written again. The run stops with an error when
the saved inputs and MEP do not match the command.

## Pitfalls and recovery

- **`-s` given more than once.** Use one `-s` occurrence; each following Python literal is one sequential stage. Repeating the flag is rejected. Quote each literal with single quotes outside and double quotes inside.
- **Charge not checked before a long job.** `--dry-run` validates inputs and prints the plan, then exits before scan, MEP, TSOPT, IRC, freq, and DFT. With `-c/--center`, it runs extraction in a temporary directory to validate the derived charge and electron parity, then deletes it.
- **`--refine-path` (off by default).** Refinement can improve a poor TS seed but may split a bad path into unnecessary segments and greatly increase cost. Extra segments are candidates, not proof of hidden intermediates.
- **Cycle limits.** `--max-cycles-gsm` and `--dmf-max-iterations` bound only the MEP stage; scan, TS, IRC, freq, and DFT have their own limits (for example `--tsopt-max-cycles`, `--irc-max-cycles`).
- **Status is not `success`.** Read `scientific_status_reasons`, then the matching block of `summary.log`. Stage `result.json` files are in `segments/seg_NN/ts/` and `irc/`, and under `_work/` for the scan and `path-opt`; freq and DFT write none.
- **A segment directory exists but the stage failed.** `segments/seg_NN/` is created when post-processing starts and can be partial; check `summary.json` and the stage `result.json`, not the directory.
- **TS stops before IRC.** IRC starts only when the TS optimization converged, its final Hessian was computed, and n_imag ≥ 1. With n_imag ≥ 2, IRC runs with a warning as a diagnostic. Check `post_segments[].tsopt.reaction_mode_source` for the mode used. It is `mep-reference-overlap` when matched to the MEP tangent, `optimizer-followed` when matched to the mode tracked by the optimizer (including Dimer and TS-only runs), or `lowest-imaginary` as a fallback. Always inspect its displacement before assigning the path. With n_imag = 0, a cycle limit (no final Hessian, so no n_imag), a plateau stop (`--stop-plateau`; the Hessian still gives n_imag), or a skipped final Hessian, that segment stops before IRC and keeps its TS files in `segments/seg_NN/ts/`; the other segments are still post-processed. A final Hessian that fails with an error ends the whole run (`execution_status` `failed`, exit 1). Next: [Wrong n_imag after tsopt](../pdb2reaction-overview/ts-strategy.md#wrong-n_imag-after-tsopt) and [When the TS does not come out](../pdb2reaction-overview/ts-strategy.md#when-the-ts-does-not-come-out).
- **`--dft` with `-b dft`.** The run stops at startup. Run `pdb2reaction dft` or `pdb2reaction sp -b dft` as a separate job.
- **UMA with `--uma-workers` above 1 and an explicit `Analytical` Hessian.** See [Cross-cutting pitfalls](SKILL.md#cross-cutting-pitfalls).
- **`_work/`.** It holds intermediate files, including the TS candidates (HEI); keep it while you use them.

## Outputs

Cite `segments/seg_NN/seg_NN_reactant.*`, `seg_NN_ts.*`, and `seg_NN_product.*` (written with
`--tsopt`). `summary.json` and `summary.log` sit at the top of `--out-dir` once
the run reaches its summary; an early input error leaves neither. The top level
also has `mep_trj.xyz` (and `.pdb`), `energy_diagram_MEP.png`, and
`energy_diagram_*_all.png`. Each `seg_NN/` has `ts/`, `irc/`,
`freq/{R,TS,P}/` (`--thermo`), and `dft/{R,TS,P}/` (`--dft`). `_work/` has
`models/` (with `-c`), `scan/` (with `-s`), and `path_opt/` (`path_search/` with
`--refine-path`) with the TS candidates `hei_seg_NN.*` and MEP scratch
`seg_NNN_<tag>/`. Full tree: [Output tree](../pdb2reaction-overview/outputs.md#output-tree).

## Next step

- Mode pages: [all-endpoint-mep.md](all-endpoint-mep.md), [all-scan-list.md](all-scan-list.md), [all-ts-only.md](all-ts-only.md).
- The stages it runs: [extract.md](extract.md), [path.md](path.md), [tsopt.md](tsopt.md), [irc.md](irc.md), [freq.md](freq.md), [dft.md](dft.md).
- [Reading outputs](../pdb2reaction-overview/outputs.md): `summary.json` keys and R/TS/P paths.
- Defaults (`OUT_DIR_ALL` and the per-stage `*_KW`): [Where flags and defaults live](SKILL.md#where-flags-and-defaults-live).
