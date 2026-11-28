#!/usr/bin/env python3
import os
import shlex
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path


_H2O_XYZ = """3
Water, Angstrom
O 0.000000 0.000000 0.117300
H 0.000000 0.757200 -0.469200
H 0.000000 -0.757200 -0.469200
"""

_GROUND_STATE_INPUT = """**DIRAC
.TITLE
Water X2CAMF qcbench paper route
.WAVE FUNCTIONS
**INTEGRALS
.NUCMOD
 1
*READIN
.UNCONTRACT
**HAMILTONIAN
.X2C
**WAVE FUNCTIONS
.SCF
.EXACC
*SCF
.CLOSED SHELL
10
.EVCCNV
1.0E-10 1.0E-8
**EXACC
.OCCUPIED
1..5
.VIRTUAL
6..7
.PRINT
5
.NCYCLES
80
.MOINT_SCHEME
43
.TCONVERG
1.0D-8
.CHOLESKY
1.0D-8
**MOLECULE
*COORDINATES
.UNITS
AU
*SYMMETRY
.NOSYM
*BASIS
.DEFAULT
STO-3G
*END OF
"""

_EOM_INPUT = """**DIRAC
.TITLE
Water X2CAMF qcbench EOM paper route
.WAVE FUNCTIONS
**INTEGRALS
.NUCMOD
 1
*READIN
.UNCONTRACT
**HAMILTONIAN
.X2C
**WAVE FUNCTIONS
.SCF
.EXACC
*SCF
.CLOSED SHELL
10
.EVCCNV
1.0E-10 1.0E-8
**EXACC
.OCCUPIED
1..5
.VIRTUAL
6..7
.EXEOM
1
.PRINT
1
.NCYCLES
80
.MOINT_SCHEME
43
.TCONVERG
1.0D-8
.CHOLESKY
1.0D-8
*EXEOM
.NROOTS
3
.FLAVOR
EE
*CCDIAG
.CONVERG
1.0D-7
.MAXSIZE
50
.MAXITER
50
**MOLECULE
*COORDINATES
.UNITS
AU
*SYMMETRY
.NOSYM
*BASIS
.DEFAULT
STO-3G
*END OF
"""


def _pam_executable(pam):
    value = pam if pam is not None else os.environ.get("DIRAC_PAM")
    if not value:
        raise RuntimeError(
            "DIRAC pam is unavailable: pass pam=/path/to/pam or set DIRAC_PAM"
        )
    executable = Path(value).expanduser().resolve()
    if not executable.is_file():
        raise FileNotFoundError(f"DIRAC pam does not exist or is not a file: {executable}")
    if not os.access(executable, os.X_OK):
        raise PermissionError(f"DIRAC pam is not executable: {executable}")
    return executable


def _output_block(label, output):
    return f"{label}:\n{output if output else '<empty>'}"


@contextmanager
def dirac_recording(method="ccsd", pam=None):
    """Run a compact DIRAC route and yield its temporary recorded manifest path."""
    inputs = {
        "ccsd": ("sto3g.inp", _GROUND_STATE_INPUT),
        "ccsd_t": ("sto3g.inp", _GROUND_STATE_INPUT),
        "eom": ("sto3g_eom.inp", _EOM_INPUT),
    }
    if method not in inputs:
        raise ValueError(
            f"Unknown DIRAC recording method {method!r}; expected ccsd, ccsd_t, or eom"
        )
    executable = _pam_executable(pam)
    input_name, input_data = inputs[method]

    with tempfile.TemporaryDirectory(prefix="qcbench_dirac_") as temporary_directory:
        work_directory = Path(temporary_directory)
        record_directory = work_directory / "recorded"
        record_directory.mkdir()
        input_path = work_directory / input_name
        geometry_path = work_directory / "h2o.xyz"
        input_path.write_text(input_data, encoding="utf-8")
        geometry_path.write_text(_H2O_XYZ, encoding="utf-8")

        environment = os.environ.copy()
        environment["QCBENCH_RECORD_DIR"] = str(record_directory.resolve())
        command = [
            str(executable),
            f"--inp={input_path.name}",
            f"--mol={geometry_path.name}",
        ]
        try:
            result = subprocess.run(
                command,
                cwd=work_directory,
                env=environment,
                capture_output=True,
                text=True,
                check=False,
            )
        except OSError as error:
            raise RuntimeError(
                f"Could not execute DIRAC pam command {shlex.join(command)}: {error}"
            ) from error

        if result.returncode != 0:
            raise RuntimeError(
                f"DIRAC pam failed with exit status {result.returncode}: "
                f"{shlex.join(command)}\n"
                + _output_block("stdout", result.stdout)
                + "\n"
                + _output_block("stderr", result.stderr)
            )

        manifest = record_directory / "manifest.json"
        if not manifest.is_file():
            raise RuntimeError(
                f"DIRAC pam exited successfully but did not create {manifest}\n"
                + _output_block("stdout", result.stdout)
                + "\n"
                + _output_block("stderr", result.stderr)
            )
        yield manifest
