"""Gaussian 16 for ``pdb2reaction --calc-file``.

Settings are read from these environment variables (default in brackets):

  G16_COMMAND   Gaussian program                          [g16]
  G16_ROUTE     method, basis, and other route keywords   [B3LYP/def2SVP EmpiricalDispersion=GD3BJ]
  G16_NPROCS    CPU cores (%nprocshared)                  [4]
  G16_MEM       memory (%mem)                             [8GB]
  G16_WORKDIR   work directory for input and output files [g16_runs]

The charge and multiplicity come from -q and -m. Each calculator writes
Gaussian.com and Gaussian.log to its own subdirectory of G16_WORKDIR. Set up
Gaussian as for any g16 run (g16root, GAUSS_SCRDIR).

    pdb2reaction opt -i model.xyz --calc-file g16_calc.py -q 0 -m 1
"""

import os
import tempfile

from ase.calculators.gaussian import Gaussian


def get_calculator(charge=0, spin=1, **kwargs):
    workdir = os.path.abspath(os.environ.get("G16_WORKDIR", "g16_runs"))
    os.makedirs(workdir, exist_ok=True)
    return Gaussian(
        command=os.environ.get("G16_COMMAND", "g16") + " < PREFIX.com > PREFIX.log",
        directory=tempfile.mkdtemp(prefix="g16_", dir=workdir),
        nprocshared=os.environ.get("G16_NPROCS", "4"),
        mem=os.environ.get("G16_MEM", "8GB"),
        extra=os.environ.get("G16_ROUTE", "B3LYP/def2SVP EmpiricalDispersion=GD3BJ"),
        force="",  # energy and forces from one run
        charge=charge,
        mult=spin,  # pdb2reaction passes the multiplicity as spin
    )
