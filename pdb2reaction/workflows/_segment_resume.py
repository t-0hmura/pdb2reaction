"""Verified state for resuming ``all`` post-processing at one segment."""

from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path
import re
import shutil
from typing import Any, Iterable, Mapping, Sequence

import click


# 2: DFT energies of older versions are not comparable (solvent of --dft).
SCHEMA_VERSION = 2
_SEGMENT_PATH = re.compile(r"(?:^|/)segments/seg_(\d+)(?:/|$)")
_REGENERATED_ROOT_OUTPUTS = {
    "summary.json",
    "summary.log",
    "irc_plot_all.png",
    "energy_diagram_MLIP_all.png",
    "energy_diagram_G_MLIP_all.png",
    "energy_diagram_DFT_all.png",
    "energy_diagram_G_DFT_plus_MLIP_all.png",
}


def file_sha256(path: Path) -> str:
    digest = sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _fingerprint(path: Path) -> dict[str, Any]:
    resolved = Path(path).resolve()
    if not resolved.is_file():
        raise click.ClickException(f"Resume identity input is missing: {resolved}")
    return {
        "path": str(resolved),
        "size": resolved.stat().st_size,
        "sha256": file_sha256(resolved),
    }


def build_resume_identity(
    *,
    inputs: Sequence[Path],
    ref_pdb: Path | None,
    pipeline_mode: str,
    path_request: Mapping[str, Any],
    calculator_identity: Mapping[str, Any],
    charge: int,
    spin: int,
) -> dict[str, Any]:
    """Build the immutable identity required to reuse an existing MEP."""

    return {
        "schema_version": SCHEMA_VERSION,
        "pipeline_mode": str(pipeline_mode),
        "inputs": [_fingerprint(path) for path in inputs],
        "ref_pdb": None if ref_pdb is None else _fingerprint(ref_pdb),
        "path_request": json.loads(json.dumps(path_request, sort_keys=True)),
        "calculator_identity": json.loads(
            json.dumps(calculator_identity, sort_keys=True)
        ),
        "charge": int(charge),
        "spin": int(spin),
    }


def validate_resume_identity(
    recorded: Any,
    current: Mapping[str, Any],
    *,
    segment: int | None,
    available_segments: Iterable[int],
) -> None:
    """Reject a resume request unless the saved MEP has the same identity."""

    if not isinstance(recorded, Mapping):
        raise click.UsageError(
            "This output predates verified segment resume. Run the MEP once with "
            "this version before resuming."
        )
    if recorded.get("schema_version") != SCHEMA_VERSION:
        raise click.UsageError(
            "This output was written by another version of the program, whose energies "
            "are not comparable. Rerun it from the start in a new --out-dir."
        )
    available = sorted({int(value) for value in available_segments if int(value) > 0})
    if segment is not None and segment not in available:
        rendered = ", ".join(str(value) for value in available) or "none"
        raise click.BadParameter(
            f"segment {segment} is not present in the saved MEP; available: {rendered}",
            param_hint="--resume-segment",
        )
    for key in (
        "pipeline_mode",
        "inputs",
        "ref_pdb",
        "path_request",
        "calculator_identity",
        "charge",
        "spin",
    ):
        if recorded.get(key) != current.get(key):
            raise click.UsageError(
                f"The run cannot reuse the saved MEP because {key} changed. "
                "Repeat the original path/extraction/calculator settings and change only "
                "post-processing options."
            )


def _segment_satisfies_request(
    item: Mapping[str, Any],
    *,
    require_tsopt: bool = False,
    require_thermo: bool = False,
    require_dft: bool = False,
) -> bool:
    """Return whether a saved post-segment record covers the requested stages."""
    tsopt_state = item.get("tsopt")
    if isinstance(tsopt_state, Mapping) and tsopt_state.get("continue_irc") is False:
        return True
    if require_tsopt:
        if not isinstance(item.get("mlip"), Mapping) or not item.get("irc_traj"):
            return False
    stop = item.get("pipeline_stop")
    if (
        isinstance(stop, Mapping)
        and stop.get("stage") == "endpoint_opt"
        and stop.get("reason") == "endpoint_not_converged"
    ):
        return True
    if require_thermo and not isinstance(item.get("gibbs_mlip"), Mapping):
        return False
    if require_dft:
        dft = item.get("dft")
        if not isinstance(dft, Mapping):
            return False
        if dft.get("scientific_status") == "failed":
            return False
        if require_thermo and not isinstance(item.get("gibbs_dft_mlip"), Mapping):
            return False
    return True


def next_resume_segment(
    summary: Mapping[str, Any],
    segments: Iterable[int],
    *,
    require_tsopt: bool = False,
    require_thermo: bool = False,
    require_dft: bool = False,
) -> int:
    """Select the first segment without a finished post-processing record."""
    available = sorted({int(index) for index in segments if int(index) > 0})
    end = max(available, default=0) + 1
    finished = {
        int(item["index"])
        for item in retained_post_segments(summary, end)
        if _segment_satisfies_request(
            item,
            require_tsopt=require_tsopt,
            require_thermo=require_thermo,
            require_dft=require_dft,
        )
    }
    return next((index for index in available if index not in finished), end)


def validate_resume_post_precision(
    recorded_summary: Mapping[str, Any],
    current: Any,
    *,
    segment: int,
) -> None:
    """Stop when the kept segments were post-processed at another precision."""

    if not retained_post_segments(recorded_summary, segment):
        return  # no earlier segment is kept
    # A root written before --precision-post post-processed at --precision.
    recorded = recorded_summary.get(
        "mlip_precision_post", recorded_summary.get("mlip_precision")
    )
    if recorded != current:
        raise click.UsageError(
            f"Resuming at segment {int(segment)} cannot keep the results of the earlier "
            f"segments because the post-processing precision changed ({recorded} in the "
            f"saved run, {current} now). Repeat --precision-post {recorded}, or use "
            "--resume-segment 1 to recompute every segment."
        )


def load_previous_manifest(path: Path, *, out_dir: Path) -> dict[str, Any]:
    try:
        payload = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise click.ClickException(
            f"Cannot read the saved run manifest required for resume: {path}: {exc}"
        ) from exc
    produced = payload.get("produced") if isinstance(payload, dict) else None
    if not isinstance(produced, dict):
        raise click.ClickException(f"Saved run manifest is invalid: {path}")
    root = Path(out_dir).resolve()
    for key, entry in produced.items():
        # Stage outputs may live in an explicit external directory. Resume
        # verifies and adopts only saved MEP sources and public deliverables.
        if not key.startswith(("path.", "output.public.")):
            continue
        if not isinstance(entry, dict) or not isinstance(entry.get("stamp"), dict):
            raise click.ClickException(f"Saved artifact entry is invalid: {key}")
        artifact = Path(str(entry.get("path", ""))).resolve()
        if not artifact.is_relative_to(root):
            raise click.ClickException(
                f"Saved artifact escapes the output directory: {artifact}"
            )
        if not entry["stamp"].get("sha256"):
            raise click.ClickException(
                f"Saved artifact lacks a verification digest: {artifact}"
            )
    return payload


def retained_public_artifact(
    path: Path, *, out_dir: Path, resume_segment: int
) -> bool:
    """Return whether a prior public output stays valid after invalidation."""

    relative = Path(path).resolve().relative_to(Path(out_dir).resolve()).as_posix()
    if relative in _REGENERATED_ROOT_OUTPUTS:
        return False
    match = _SEGMENT_PATH.search(relative)
    if match is not None:
        return int(match.group(1)) < int(resume_segment)
    return True


def resume_checkpoint(summary: Mapping[str, Any], segment: int) -> dict[str, Any]:
    """Keep the MEP and completed prefix before invalidating post-processing."""
    checkpoint = dict(summary)
    for key in (
        "pipeline_stop", "stopped_segments", "rate_limiting_step",
        "overall_reaction_energy_kcal", "overall_reaction_energy_method",
        "observed_item_ids", "key_output_files", "current_output_paths",
    ):
        checkpoint.pop(key, None)
    checkpoint.update(
        post_segments=retained_post_segments(summary, segment),
        energy_diagrams=retained_energy_diagrams(summary, segment),
        resumed_from_segment=segment,
        stopped_before_irc=False,
        execution_status="failed",
        scientific_status="failed",
        scientific_status_reasons=["post-processing in progress"],
    )
    return checkpoint


def invalidate_from_segment(out_dir: Path, segment: int) -> list[Path]:
    """Remove stale post outputs while preserving the MEP and resume summary."""

    root = Path(out_dir).resolve()
    removed: list[Path] = []
    segments_root = root / "segments"
    if segments_root.is_dir():
        for candidate in segments_root.glob("seg_[0-9][0-9]*"):
            try:
                index = int(candidate.name.split("_", 1)[1])
            except (IndexError, ValueError):
                continue
            if index >= int(segment):
                if candidate.is_dir() and not candidate.is_symlink():
                    shutil.rmtree(candidate)
                else:
                    candidate.unlink(missing_ok=True)
                removed.append(candidate)
    for name in _REGENERATED_ROOT_OUTPUTS - {"summary.json"}:
        candidate = root / name
        if candidate.is_file() or candidate.is_symlink():
            candidate.unlink(missing_ok=True)
            removed.append(candidate)
    return removed


def retained_post_segments(summary: Mapping[str, Any], segment: int) -> list[dict[str, Any]]:
    retained: list[dict[str, Any]] = []
    for item in summary.get("post_segments", []) or []:
        if not isinstance(item, dict):
            continue
        try:
            index = int(item.get("index", 0) or 0)
        except (TypeError, ValueError):
            continue
        if 0 < index < int(segment):
            retained.append(dict(item))
    return retained


def retained_energy_diagrams(summary: Mapping[str, Any], segment: int) -> list[dict[str, Any]]:
    retained: list[dict[str, Any]] = []
    for item in summary.get("energy_diagrams", []) or []:
        if not isinstance(item, dict):
            continue
        image = str(item.get("image") or item.get("diagram") or "")
        name = Path(image).name
        if name in _REGENERATED_ROOT_OUTPUTS or name.endswith("_all.png"):
            continue
        if not image and str(item.get("name", "")).startswith("energy_diagram_") and "mep" not in item["name"].lower():
            continue  # no plot was written, so its segment is unknown
        match = _SEGMENT_PATH.search(image.replace("\\", "/"))
        if match is not None and int(match.group(1)) >= int(segment):
            continue
        retained.append(dict(item))
    return retained
