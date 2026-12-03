"""Gaussian Cartesian coordinate units."""

from pathlib import Path
import re

from pysisyphus.constants import BOHR2ANG


_GAUSSIAN_UNITS_RE = re.compile(
    r"\bUnits\s*(?:=\s*(?:\(([^()]*)\)|([^\s,()]+))|\(([^()]*)\))",
    re.IGNORECASE,
)


def gaussian_length_to_angstrom(route: str, path: Path) -> float:
    """Return the Cartesian length scale specified in a Gaussian route section."""
    scales = set()
    for match in _GAUSSIAN_UNITS_RE.finditer(route):
        options = next(group for group in match.groups() if group is not None)
        for option in re.split(r"[\s,]+", options.strip().lower()):
            if option in {"deg", "degrees", "rad", "radians"}:
                continue
            if option in {"ang", "angstrom", "angstroms"}:
                scales.add(1.0)
            elif option in {"au", "bohr", "bohrs"}:
                scales.add(BOHR2ANG)
            else:
                raise ValueError(f"Unsupported Gaussian Units option {option!r} in {path}.")
    if len(scales) > 1:
        raise ValueError(f"Conflicting Gaussian Units length options in {path}.")
    return next(iter(scales), 1.0)
