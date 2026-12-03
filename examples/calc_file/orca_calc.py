"""ORCA for ``pdb2reaction --calc-file``.

Settings are read from these environment variables (default in brackets):

  ORCA_COMMAND       full path of the orca program              [orca found on PATH]
  ORCA_SIMPLE_INPUT  keywords of the "!" line; EnGrad is added  [B3LYP D3BJ def2-SVP]
  ORCA_NPROCS        CPU cores (%pal nprocs)                    [4]
  ORCA_MAXCORE       memory per core in MB (%maxcore)           [2000]
  ORCA_WORKDIR       work directory for input and output files  [orca_runs]

The charge and multiplicity come from -q and -m. Each calculator writes
orca.inp, orca.out, and orca.engrad to its own subdirectory of ORCA_WORKDIR.

    pdb2reaction opt -i model.xyz --calc-file orca_calc.py -q 0 -m 1
"""

import os
import shutil
import tempfile

from ase.calculators.orca import ORCA, OrcaProfile


def get_calculator(charge=0, spin=1, **kwargs):
    workdir = os.path.abspath(os.environ.get("ORCA_WORKDIR", "orca_runs"))
    os.makedirs(workdir, exist_ok=True)
    command = os.environ.get("ORCA_COMMAND") or shutil.which("orca") or "orca"
    nprocs = os.environ.get("ORCA_NPROCS", "4")
    maxcore = os.environ.get("ORCA_MAXCORE", "2000")
    return ORCA(
        profile=OrcaProfile(command=command),
        directory=tempfile.mkdtemp(prefix="orca_", dir=workdir),
        orcasimpleinput=os.environ.get("ORCA_SIMPLE_INPUT", "B3LYP D3BJ def2-SVP") + " EnGrad",
        orcablocks=f"%pal nprocs {nprocs} end\n%maxcore {maxcore}",
        charge=charge,
        mult=spin,  # pdb2reaction passes the multiplicity as spin
    )
