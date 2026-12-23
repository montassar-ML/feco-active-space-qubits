"""Simulated quantum methods on the FeCO active spaces written by feco_active_space.py.

  python feco_quantum.py vqe BASIS QUBITS     variational circuit with optimized angles
  python feco_quantum.py sqd BASIS QUBITS     sample a circuit, then diagonalize classically

The quantum state is simulated without hardware noise. SQD is repeated with 1 percent
random bit flips, and with uniformly random bitstrings in place of the circuit.
"selected CI" is the classical method that builds the same kind of subspace without samples.
"""
import csv
import glob
import multiprocessing as mp
import os
import sys
import time
from functools import partial

import numpy as np

HARTREE_TO_CM = 219474.63
SHOTS = 100_000
CPUS = min(os.cpu_count(), 32)
METHOD, BASIS, QUBITS = sys.argv[1], sys.argv[2], int(sys.argv[3])


def load(mult):
    """Lowest exact solution of step 2 without a core orbital, and its active-space Hamiltonian."""
    from pyscf import ao2mo
    from pyscf.tools import fcidump
    names = glob.glob(f"feco_{BASIS}_{QUBITS}q_m{mult}_s?.npz")
    name = min(names, key=lambda f: (float(np.load(f)["core"]) > 0.5, float(np.load(f)["e"])))
    d = fcidump.read(name.replace(".npz", ".fcidump"), verbose=False)
    n, n_elec = d["NORB"], d["NELEC"]
    n_down = (n_elec - (mult - 1)) // 2
    return d["H1"], ao2mo.restore(1, d["H2"], n), d["ECORE"], n, (n_elec - n_down, n_down), float(np.load(name)["e"])


def reference(h1, h2, core, n, nelec):
    """Lowest ROHF determinant inside the active space, and the Hamiltonian in its orbitals."""
    from pyscf import ao2mo, gto, scf
    best = None
    for seed in range(6):
        mol = gto.M(verbose=0)
        mol.nelectron, mol.spin, mol.nao, mol.incore_anyway = sum(nelec), nelec[0] - nelec[1], n, True
        mf = scf.ROHF(mol)
        mf.get_hcore, mf.get_ovlp = lambda *_: h1, lambda *_: np.eye(n)
        mf.energy_nuc, mf._eri = lambda *_: core, ao2mo.restore(8, h2, n)
        noise = 0.3 * seed * np.random.default_rng(seed).normal(size=(n, n)) / n**0.5
        q = np.linalg.qr(np.eye(n) + noise)[0]
        mf.max_cycle, mf.level_shift = 200, 0.2
        mf.kernel(np.array([q[:, :k] @ q[:, :k].T for k in nelec]))
        mf.level_shift = 0
        mf = mf.newton()
        mf.kernel(mf.mo_coeff, mf.mo_occ)
        for _ in range(8):
            mo, _, stable, _ = mf.stability(return_status=True)
            if stable:
                break
            mf.kernel(mo, mf.mo_occ)
        if best is None or mf.e_tot < best.e_tot - 1e-7:
            best = mf
    c = best.mo_coeff
    return best, c.T @ h1 @ c, ao2mo.kernel(h2, c, compact=False).reshape(n, n, n, n)


def ccsd(mf):
    from pyscf import cc, scf
    c = cc.UCCSD(scf.addons.convert_to_uhf(mf))
    c.max_cycle, c.level_shift, c.diis_space = 300, 0.2, 12
    c.kernel()
    return c


def prepare(mult):
    """Do once per spin state: reference determinant, CCSD, and the state of the unoptimized circuit."""
    import ffsim
    t0 = time.time()
    h1, h2, core, n, nelec, exact = load(mult)
    mf, h1, h2 = reference(h1, h2, core, n, nelec)
    out = dict(h1=h1, h2=h2, core=core, n=n, nelec=nelec, exact=exact, rohf=mf.e_tot)
    note = ""
    if METHOD == "sqd":
        c = ccsd(mf)
        op = ffsim.UCJOpSpinUnbalanced.from_t_amplitudes(c.t2, t1=c.t1, n_reps=2)
        v = ffsim.apply_unitary(ffsim.hartree_fock_state(n, nelec), op, norb=n, nelec=nelec)
        h = ffsim.linear_operator(ffsim.MolecularHamiltonian(h1, h2, core), norb=n, nelec=nelec)
        out["state"] = v
        note = (f"  CCSD {1e3 * (c.e_tot - exact):.2f} (converged: {c.converged})"
                f"  circuit alone {1e3 * (np.vdot(v, h @ v).real - exact):.2f}")
    np.savez(f"prepared_{METHOD}_{BASIS}_{QUBITS}q_m{mult}.npz", **out)
    print(f"  mult {mult}  errors in mHa:  ROHF {1e3 * (mf.e_tot - exact):.2f}{note}  {time.time() - t0:.0f} s", flush=True)


def prepared(mult):
    d = np.load(f"prepared_{METHOD}_{BASIS}_{QUBITS}q_m{mult}.npz")
    return d, d["h1"], d["h2"], float(d["core"]), int(d["n"]), tuple(int(k) for k in d["nelec"]), float(d["exact"])


def vqe(job):
    """Minimize <H> + penalty * <S2 - target> over the angles of a UCJ circuit."""
    mult, layers, seed = job
    import ffsim
    from pyscf.fci.spin_op import contract_ss
    from scipy.sparse.linalg import LinearOperator
    t0 = time.time()
    _, h1, h2, core, n, nelec, exact = prepared(mult)
    start = ffsim.hartree_fock_state(n, nelec)
    h = ffsim.linear_operator(ffsim.MolecularHamiltonian(h1, h2, core), norb=n, nelec=nelec)
    dims = ffsim.dims(n, nelec)
    s = (mult - 1) / 2

    def spin2(v):
        v = v.reshape(dims)
        return (contract_ss(v.real, n, nelec) + 1j * contract_ss(v.imag, n, nelec)).ravel()

    penalized = LinearOperator(h.shape, dtype=complex, matvec=lambda v: h @ v + 0.1 * (spin2(v.ravel()) - s * (s + 1) * v.ravel()))

    def state(x):
        op = ffsim.UCJOpSpinUnbalanced.from_parameters(x, norb=n, n_reps=layers, with_final_orbital_rotation=True)
        return ffsim.apply_unitary(start, op, norb=n, nelec=nelec)

    size = ffsim.UCJOpSpinUnbalanced.n_params(n, layers, with_final_orbital_rotation=True)
    x0 = np.random.default_rng(seed).normal(0, 0.1, size)
    r = ffsim.optimize.minimize_linear_method(state, penalized, x0=x0, maxiter=100)
    v = state(r.x)
    e = np.vdot(v, h @ v).real
    s2 = np.vdot(v, spin2(v)).real
    print(f"  mult {mult}  layers {layers}  seed {seed}  angles {size}  states {v.size}"
          f"  VQE error {1e3 * (e - exact):7.3f} mHa  S2 {s2:.3f}  {time.time() - t0:.0f} s", flush=True)
    return dict(method="vqe", mult=mult, layers=layers, seed=seed, angles=size, size=v.size, e=e, exact=exact, s2=s2)


def bitstrings(kind, state, n, nelec, rng):
    """Rows of 2n bits, spin down first, as the SQD package expects."""
    import ffsim
    if kind == "random":
        def draw(k):
            bits = np.zeros((SHOTS, n), bool)
            np.put_along_axis(bits, np.argsort(rng.random((SHOTS, n)), axis=1)[:, :k], True, 1)
            return bits
        return np.hstack([draw(nelec[1]), draw(nelec[0])])
    bits = ffsim.sample_state_vector(state, norb=n, nelec=nelec, shots=SHOTS, seed=rng,
                                     bitstring_type=ffsim.BitstringType.BIT_ARRAY)
    if kind == "noisy circuit":
        bits = bits ^ (rng.random(bits.shape) < 0.01)
    return bits


def selected_ci(job):
    """Classical selected CI: grow the subspace from the reference, with a cutoff."""
    mult, cutoff, threads = job
    from pyscf import fci, lib
    lib.num_threads(threads)
    t0 = time.time()
    _, h1, h2, core, n, nelec, exact = prepared(mult)
    s = (mult - 1) / 2
    solver = fci.addons.fix_spin_(fci.selected_ci.SelectedCI(), ss=s * (s + 1))
    solver.select_cutoff = solver.ci_coeff_cutoff = cutoff
    solver.max_cycle, solver.conv_tol = 300, 1e-8
    _, ci = solver.kernel(h1, h2, n, nelec)
    e = solver.energy(h1, h2, ci, n, nelec) + core
    s2 = solver.spin_square(ci, n, nelec)[0]
    print(f"  mult {mult}  selected CI    cutoff {cutoff:g}  subspace {ci.size:8d}  error {1e3 * (e - exact):8.3f} mHa"
          f"  S2 {s2:.3f}  {time.time() - t0:.0f} s", flush=True)
    return dict(method="sqd", mult=mult, kind="selected CI", batch=cutoff, size=ci.size, e=e, exact=exact, s2=s2)


def sqd(job):
    mult, kind, batch, threads = job
    from pyscf import lib
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian, solve_sci_batch
    lib.num_threads(threads)
    t0 = time.time()
    d, h1, h2, core, n, nelec, exact = prepared(mult)
    bits = bitstrings(kind, d["state"], n, nelec, np.random.default_rng(1))
    s = (mult - 1) / 2
    solver = partial(solve_sci_batch, spin_sq=s * (s + 1), max_cycle=300)
    r = diagonalize_fermionic_hamiltonian(h1, h2, bits, samples_per_batch=batch, norb=n, nelec=nelec, num_batches=3,
                                          max_iterations=5, sci_solver=solver, seed=2)
    size = r.sci_state.amplitudes.size
    e, s2 = r.energy + core, r.sci_state.spin_square()
    print(f"  mult {mult}  {kind:13s}  batch {batch:5d}  different bitstrings {len(np.unique(bits, axis=0)):6d}  subspace {size:8d}"
          f"  error {1e3 * (e - exact):8.3f} mHa  S2 {s2:.3f}  {time.time() - t0:.0f} s", flush=True)
    return dict(method="sqd", mult=mult, kind=kind, batch=batch, size=size, e=e, exact=exact, s2=s2)


if __name__ == "__main__":
    print(f"{METHOD.upper()}, basis {BASIS}, {QUBITS} qubits. Errors are against the exact step 2 energy.", flush=True)
    if METHOD == "vqe":
        layer_counts = (1, 2) if QUBITS == 12 else (1,)
        jobs, run = [(m, layers, seed) for layers in layer_counts for m in (3, 5) for seed in range(3)], vqe
        workers = min(len(jobs), CPUS)
    else:
        workers = min(8, CPUS)
        # Large random batches would simply cover the whole space, so random stops at 100.
        jobs = [(m, kind, batch, max(1, CPUS // workers)) for kind in ("circuit", "noisy circuit", "random")
                for batch in (30, 100, 300, 1000) for m in (3, 5) if kind != "random" or batch <= 100]
        run = sqd
    pool = mp.get_context("spawn").Pool
    with pool(2) as p:
        p.map(prepare, (3, 5), chunksize=1)
    with pool(workers) as p:
        rows = p.map(run, jobs, chunksize=1)
        if METHOD == "sqd":
            rows += p.map(selected_ci, [(m, c, max(1, CPUS // workers)) for c in (0.03, 0.01, 0.003, 0.001) for m in (3, 5)], chunksize=1)
    with open(f"quantum_{METHOD}_{BASIS}_{QUBITS}q.csv", "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    exact = {r["mult"]: r["exact"] for r in rows}
    print(f"Gap, quintet minus triplet, in cm-1. Exact in this space: {(exact[5] - exact[3]) * HARTREE_TO_CM:.0f}")
    keys = ("layers", "seed") if METHOD == "vqe" else ("kind", "batch")
    e = {(r["mult"],) + tuple(r[k] for k in keys): r["e"] for r in rows}
    for a, b in dict.fromkeys(k[1:] for k in e):
        print(f"  {keys[0]} {a}  {keys[1]} {b}  gap {(e[5, a, b] - e[3, a, b]) * HARTREE_TO_CM:.0f}")
