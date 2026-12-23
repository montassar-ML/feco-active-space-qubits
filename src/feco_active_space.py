"""FeCO triplet and quintet in active spaces of 12, 20, 24 and 28 qubits.

Each active space is solved exactly (CASSCF: exact inside the space, with the
orbitals optimized), and NEVPT2 adds the electrons outside it.
Uses the last geometry of each CP2K run.

CASSCF can exchange a nearly full valence orbital for a core orbital of iron, because
this hardly changes its energy. NEVPT2 changes by many mHa. So the two states are
compared only with spaces that hold valence orbitals.

Usage: python feco_active_space.py BASIS QUBITS [QUBITS ...]
"""
import multiprocessing as mp
import os
import sys
import time

import numpy as np

HARTREE_TO_CM = 219474.63
CPUS = min(os.cpu_count(), int(os.environ.get("CPUS", 64)))
MEMORY_MB = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") // 2**20
VALENCE = ["Fe 3d", "Fe 4s", "C 2s", "C 2p", "O 2s", "O 2p"]
# qubits: (electrons, orbitals, atomic orbitals used to choose the doubly occupied ones)
# 12: Fe 3d and 4s.  20: adds the pi and pi* orbitals of CO.
# 24: adds two sigma orbitals of CO.  28: all valence orbitals.
SPACES = {12: (8, 6, ["Fe 3d", "Fe 4s"]),
          20: (12, 10, ["Fe 3d", "Fe 4s", "C 2px", "C 2py", "O 2px", "O 2py"]),
          24: (16, 12, ["Fe 3d", "Fe 4s", "C 2p", "O 2p"]),
          28: (18, 14, VALENCE)}


def molecule(mult):
    from pyscf import gto
    atoms = open(f"feco_m{mult}-pos-1.xyz").read().strip().splitlines()[-3:]
    return gto.M(atom="\n".join(atoms), basis=BASIS, spin=mult - 1, verbose=0,
                 max_memory=MEMORY_MB // 4)


def starting_orbitals(mult, start):
    """ROHF orbitals of a triplet or quintet at the geometry of state `mult`."""
    from pyscf import scf
    mol = molecule(mult)
    mol.spin = start - 1
    mol.build()
    mf = scf.ROHF(mol).x2c()
    mf.max_cycle, mf.level_shift = 60, 0.3
    mf.kernel()
    mf.level_shift = 0
    mf = mf.newton()
    mf.kernel(mf.mo_coeff, mf.mo_occ)
    for _ in range(8):
        mo, _, stable, _ = mf.stability(return_status=True)
        if stable:
            break
        mf.kernel(mo, mf.mo_occ)
    return mf


def most_like(mol, orbitals, labels, n):
    """Rotate the orbitals. Return the n most like the given atomic orbitals, then the rest."""
    from pyscf import gto
    ref = gto.M(atom=mol._atom, unit="Bohr", basis="minao", spin=mol.spin, verbose=0)
    ao = ref.search_ao_label(labels)
    overlap = gto.intor_cross("int1e_ovlp", ref, mol)[ao] @ orbitals
    metric = ref.intor("int1e_ovlp")[np.ix_(ao, ao)]
    _, u = np.linalg.eigh(overlap.T @ np.linalg.solve(metric, overlap))
    rotated = orbitals @ u[:, ::-1]
    return rotated[:, :n], rotated[:, n:]


def core_share(mol, active, dm1):
    """Share of core atomic orbitals in the natural orbital that has the most of them."""
    from pyscf import gto
    ref = gto.M(atom=mol._atom, unit="Bohr", basis="minao", spin=mol.spin, verbose=0)
    w, v = np.linalg.eigh(ref.intor("int1e_ovlp"))
    natural = active @ np.linalg.eigh(dm1)[1]
    weight = (v / w**0.5 @ v.T @ gto.intor_cross("int1e_ovlp", ref, mol) @ natural)**2
    core = np.setdiff1d(np.arange(ref.nao), ref.search_ao_label(VALENCE))
    return weight[core].sum(axis=0).max()


def solve(job):
    qubits, mult, start, threads = job
    from pyscf import fci, lib, mcscf
    from pyscf.tools import fcidump
    lib.num_threads(threads)
    t0 = time.time()
    n_elec, n_orb, labels = SPACES[qubits]
    mf = starting_orbitals(mult, start)
    double, single, empty = (mf.mo_coeff[:, mf.mo_occ == n] for n in (2, 1, 0))
    n_single = single.shape[1]
    n_double = (n_elec - n_single) // 2
    n_empty = n_orb - n_double - n_single
    valence, core = most_like(mf.mol, double, VALENCE, (18 - n_single) // 2)
    active_d, inactive = most_like(mf.mol, valence, labels, n_double)
    active_e, rest = most_like(mf.mol, empty, VALENCE, n_empty)
    orbitals = np.hstack([core, inactive, active_d, single, active_e, rest])

    n_down = (n_elec - (mult - 1)) // 2
    mc = mcscf.CASSCF(mf, n_orb, (n_elec - n_down, n_down))
    mc.fcisolver = fci.direct_spin1.FCI(mf.mol)
    mc.fcisolver.max_cycle = 200
    s = (mult - 1) / 2
    mc.fix_spin_(ss=s * (s + 1), shift=0.2)
    mc.max_cycle_macro, mc.conv_tol = 30, 1e-5
    mc.kernel(orbitals)
    # Tight second-order convergence. Without it the NEVPT2 energy moves by 1 to 2 mHa.
    mc = mc.newton()
    mc.max_cycle_macro, mc.conv_tol, mc.conv_tol_grad = 40, 1e-8, 1e-4
    mc.kernel(mc.mo_coeff, mc.ci)
    dm1 = mc.fcisolver.make_rdm1(mc.ci, n_orb, mc.nelecas)
    s2 = fci.spin_op.spin_square(mc.ci, n_orb, mc.nelecas)[0]
    core = core_share(mf.mol, mc.mo_coeff[:, mc.ncore:mc.ncore + n_orb], dm1)
    # The Hamiltonian of the active space: this is what a quantum computer gets in step 3.
    h1, core_energy = mc.get_h1eff()
    fcidump.from_integrals(f"feco_{BASIS}_{qubits}q_m{mult}_s{start}.fcidump", h1,
                           mc.get_h2eff(), n_orb, n_elec, nuc=core_energy, ms=mult - 1)
    np.savez(f"feco_{BASIS}_{qubits}q_m{mult}_s{start}.npz", mo=mc.mo_coeff, e=mc.e_tot,
             ci=mc.ci, dm1=dm1, core=core)
    out = dict(qubits=qubits, mult=mult, start=start, e=mc.e_tot, ok=mc.converged, s2=s2, core=core,
               occ=np.linalg.eigvalsh(dm1)[::-1], size=mc.ci.size, t=time.time() - t0)
    print(f"  {qubits} qubits  mult {mult}  start {start}  E = {mc.e_tot:.7f} Ha  S2 = {s2:.3f}  "
          f"converged: {mc.converged}  core share {100 * core:.0f}%  {out['t']:.0f} s", flush=True)
    return out


def nevpt2(job):
    """NEVPT2 on one saved CASSCF solution."""
    qubits, mult, start, threads = job
    from pyscf import fci, lib, mcscf, mrpt, scf
    lib.num_threads(threads)
    t0 = time.time()
    n_elec, n_orb, _ = SPACES[qubits]
    n_down = (n_elec - (mult - 1)) // 2
    data = np.load(f"feco_{BASIS}_{qubits}q_m{mult}_s{start}.npz")
    mc = mcscf.CASCI(scf.ROHF(molecule(mult)).x2c(), n_orb, (n_elec - n_down, n_down))
    mc.fcisolver = fci.direct_spin1.FCI(mc.mol)
    s = (mult - 1) / 2
    mc.fix_spin_(ss=s * (s + 1), shift=0.2)
    mc.kernel(data["mo"], ci0=data["ci"])
    assert abs(mc.e_tot - data["e"]) < 1e-5
    total = mc.e_tot + mrpt.NEVPT(mc).kernel()
    print(f"  {qubits} qubits  mult {mult}  start {start}  NEVPT2 E = {total:.6f} Ha  {time.time() - t0:.0f} s", flush=True)
    return total


BASIS = sys.argv[1] if len(sys.argv) > 1 else "cc-pvdz-dk"

if __name__ == "__main__":
    sizes = [int(q) for q in sys.argv[2:]] or [12, 20, 24, 28]
    pool = mp.get_context("spawn").Pool
    print(f"Basis {BASIS}. Ideal S2: 2 for the triplet, 6 for the quintet", flush=True)
    best, gaps = {}, {}
    for q in sizes:
        print(f"{q} qubits = {SPACES[q][0]} electrons in {SPACES[q][1]} orbitals", flush=True)
        with pool(4) as p:
            jobs = [(q, m, start, max(1, CPUS // 4)) for m in (3, 5) for start in (5, 3)]
            rows = p.map(solve, jobs, chunksize=1)
        lowest = {}
        for m in (3, 5):
            found = sorted((r for r in rows if r["mult"] == m), key=lambda r: r["e"])
            lowest[m] = found[0]
            b = best[q, m] = next((r for r in found if r["core"] < 0.5), found[0])
            if b is not lowest[m]:
                print(f"  mult {m}  start {lowest[m]['start']} is lower by {1e3 * (b['e'] - lowest[m]['e']):.3f} mHa, "
                      "but it holds a core orbital, so it is not used")
            if b["core"] >= 0.5:
                print(f"  mult {m}  WARNING: every solution holds a core orbital")
            print(f"  mult {m}  start {b['start']}  E = {b['e']:.6f} Ha  converged: {b['ok']}  size {b['size']:,}  orbital occupations",
                  " ".join(f"{x:.2f}" for x in b["occ"]))
        gap = {"CASSCF": best[q, 5]["e"] - best[q, 3]["e"]}
        print(f"  {q} qubits  CASSCF gap {gap['CASSCF'] * HARTREE_TO_CM:.0f} cm-1", flush=True)
        jobs = sorted({(q, m, r["start"]) for m in (3, 5) for r in (best[q, m], lowest[m])})
        with pool(len(jobs)) as p:
            e = dict(zip(jobs, p.map(nevpt2, [j + (max(1, CPUS // len(jobs)),) for j in jobs], chunksize=1)))
        gap["NEVPT2"], unbalanced = (e[q, 5, s[5]["start"]] - e[q, 3, s[3]["start"]]
                                     for s in ({m: best[q, m] for m in (3, 5)}, lowest))
        if len(jobs) > 2:
            print(f"  {q} qubits  NEVPT2 gap with the core orbital in the space: {unbalanced * HARTREE_TO_CM:.0f} cm-1", flush=True)
        gaps[q] = gap
    print("Gap, quintet minus triplet, in cm-1")
    for q in sizes:
        print(f"  {q} qubits " + "".join(f"  {k} {g * HARTREE_TO_CM:6.0f}" for k, g in gaps[q].items()))
    print("  Experiment 1135 +/- 25")
