"""FeCO triplet and quintet: find the lowest Hartree-Fock solution, then CCSD(T).

Uses the last geometry of each CP2K run. Usage: python feco_abinitio.py BASIS
"""
import multiprocessing as mp
import os
import sys

BASIS = sys.argv[1] if len(sys.argv) > 1 else "cc-pvtz-dk"
GUESSES = ("minao", "atom", "huckel", "sap")
# "flip i j": take the quintet, move one electron from the i-th highest up orbital
# to the j-th empty down orbital. This finds triplets that the usual guesses miss.
FLIPS = tuple(f"flip {i} {j}" for i in range(4) for j in range(3))
CPUS = min(os.cpu_count(), 64)
MEMORY_MB = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") // 2**20


def mean_field(mult, spin):
    """Scalar-relativistic UHF at the CP2K geometry of one state."""
    from pyscf import gto, scf
    atoms = open(f"feco_m{mult}-pos-1.xyz").read().strip().splitlines()[-3:]
    mol = gto.M(atom="\n".join(atoms), basis=BASIS, spin=spin, verbose=0,
                max_memory=MEMORY_MB // 3)
    return scf.UHF(mol).x2c()


def solve(mf, dm):
    """Converge, then follow instabilities down to a stable solution."""
    mf.max_cycle, mf.level_shift = 60, 0.3
    mf.kernel(dm)
    mf.level_shift = 0
    mf = mf.newton()
    mf.kernel(mf.mo_coeff, mf.mo_occ)
    for _ in range(8):
        mo, _, stable, _ = mf.stability(return_status=True)
        if stable:
            break
        mf.kernel(mo, mf.mo_occ)
    return mf, bool(mf.converged and stable)


def hartree_fock(job):
    mult, guess, threads = job
    from pyscf import lib
    lib.num_threads(threads)
    mf = mean_field(mult, mult - 1)
    if guess.startswith("flip"):
        i, j = map(int, guess.split()[1:])
        quintet, _ = solve(mean_field(mult, 4), None)
        n_up, n_down = quintet.mol.nelec
        occ = quintet.mo_occ.copy()
        occ[0][n_up - 1 - i] = 0
        occ[1][n_down + j] = 1
        dm = quintet.make_rdm1(quintet.mo_coeff, occ)
    else:
        dm = mf.get_init_guess(key=guess)
    mf, ok = solve(mf, dm)
    return mult, guess, mf.e_tot, mf.spin_square()[0], ok, mf.mo_coeff, mf.mo_occ


def coupled_cluster(job):
    """CCSD(T) on the lowest solution; Fe 1s2s2p and C, O 1s are frozen."""
    mult, mo, occ, threads = job
    from pyscf import cc, lib
    lib.num_threads(threads)
    mf = mean_field(mult, mult - 1).newton()
    mf.kernel(mo, occ)
    c = cc.UCCSD(mf, frozen=7)
    c.max_cycle = 200
    c.kernel()
    return mult, c.converged, c.e_tot, c.e_tot + c.ccsd_t()


if __name__ == "__main__":
    pool = mp.get_context("spawn").Pool
    jobs = [(3, g) for g in GUESSES + FLIPS] + [(5, g) for g in GUESSES]
    workers = min(len(jobs), CPUS)
    with pool(workers) as p:
        found = p.map(hartree_fock, [j + (CPUS // workers,) for j in jobs], chunksize=1)
    best = {}
    print(f"Basis {BASIS}. Hartree-Fock solutions (ideal S2: 2 for the triplet, 6 for the quintet)")
    for m in (3, 5):
        rows = sorted((r for r in found if r[0] == m), key=lambda r: r[2])
        for r in rows:
            print(f"  mult {m}  {r[1]:8s} E = {r[2]:.6f} Ha  S2 = {r[3]:.3f}  stable: {r[4]}")
        best[m] = next(r for r in rows if r[4])
    sys.stdout.flush()
    with pool(2) as p:
        cc = p.map(coupled_cluster, [(m, best[m][5], best[m][6], max(1, CPUS // 2)) for m in (3, 5)])
    for m, conv, ccsd, ccsdt in cc:
        print(f"  mult {m}  CCSD = {ccsd:.6f}  CCSD(T) = {ccsdt:.6f} Ha  converged: {conv}")
    for name, e3, e5 in (("Hartree-Fock", best[3][2], best[5][2]),
                         ("CCSD", cc[0][2], cc[1][2]), ("CCSD(T)", cc[0][3], cc[1][3])):
        print(f"{name:13s} gap, quintet minus triplet: {(e5 - e3) * 219474.63:8.0f} cm-1")
    print("Experiment: 1135 +/- 25 cm-1")
