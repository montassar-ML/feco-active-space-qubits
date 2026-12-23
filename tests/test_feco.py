"""Small checks with the 12-qubit space. Run with: pytest (about one minute)"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
EXACT = {3: -1384.0218053, 5: -1384.0571864}       # CASSCF, cc-pVDZ-DK, results/active_dz.txt
ONE_THREAD = {f"{name}_NUM_THREADS": "1" for name in ("OPENBLAS", "OMP", "RAYON")}


def python(folder, code, *arguments):
    """Run code beside the scripts, which read their settings from the command line."""
    run = subprocess.run([sys.executable, "-W", "ignore", "-c", f"import sys; sys.path.insert(0, {str(ROOT / 'src')!r}); {code}",
                          *arguments], cwd=folder, capture_output=True, text=True, env=os.environ | ONE_THREAD)
    assert run.returncode == 0, run.stderr
    return [float(x) for x in run.stdout.split("RESULT")[1].split()]


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    path = tmp_path_factory.mktemp("feco")
    for m in (3, 5):
        shutil.copy(ROOT / "results" / f"feco_m{m}-pos-1.xyz", path)
    return path


@pytest.fixture(scope="module")
def casscf(folder):
    code = ("import feco_active_space as F; rows = [F.solve((12, m, 5, 2)) for m in (3, 5)]; "
            "print('RESULT', *(r['e'] for r in rows), *(r['s2'] for r in rows))")
    return python(folder, code, "cc-pvdz-dk")


def test_casscf_energies_and_spin(casscf):
    assert casscf == pytest.approx([EXACT[3], EXACT[5], 2, 6], abs=1e-5)


def test_saved_hamiltonian_gives_the_same_energy(folder, casscf):
    """The file that the quantum methods read must hold the same problem."""
    code = ("import feco_quantum as Q; from pyscf import fci; out = []\n"
            "for m in (3, 5):\n"
            "    h1, h2, core, n, nelec, _ = Q.load(m)\n"
            "    out += list(fci.direct_spin1.kernel(h1, h2, n, nelec, ecore=core, nroots=1)[:1])\n"
            "print('RESULT', *out)")
    energies = python(folder, code, "vqe", "cc-pvdz-dk", "12")
    assert energies == pytest.approx(casscf[:2], abs=1e-6)


def test_vqe_matches_the_exact_quintet(folder, casscf):
    code = "import feco_quantum as Q; Q.prepare(5); r = Q.vqe((5, 1, 0)); print('RESULT', r['e'] - r['exact'], r['s2'])"
    assert python(folder, code, "vqe", "cc-pvdz-dk", "12") == pytest.approx([0, 6], abs=1e-4)


def test_subspace_methods_stay_above_the_exact_energy(folder, casscf):
    code = ("import feco_quantum as Q; Q.prepare(3); rows = [Q.sqd((3, 'noisy circuit', 30, 1)), Q.selected_ci((3, 0.001, 1))]; "
            "print('RESULT', *(r['e'] - r['exact'] for r in rows))")
    sampled, selected = python(folder, code, "sqd", "cc-pvdz-dk", "12")
    assert -1e-6 < sampled < 0.1
    assert -1e-6 < selected < 1e-3
