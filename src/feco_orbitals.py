"""Which orbitals are inside each saved active space?

Prints the occupation and the main atomic orbitals of every natural orbital of the space.
Usage: python feco_orbitals.py BASIS QUBITS [QUBITS ...]
"""
import glob
import sys

import numpy as np
from pyscf import gto

basis = sys.argv[1]
for qubits in sys.argv[2:]:
    for name in sorted(glob.glob(f"feco_{basis}_{qubits}q_m?_s?.npz")):
        mult = int(name.split("_m")[1][0])
        atoms = open(f"feco_m{mult}-pos-1.xyz").read().strip().splitlines()[-3:]
        mol, ref = (gto.M(atom="\n".join(atoms), basis=b, spin=mult - 1, verbose=0) for b in (basis, "minao"))
        data = np.load(name)
        n_core = (mol.nelectron - round(np.trace(data["dm1"]))) // 2
        occ, u = np.linalg.eigh(data["dm1"])
        active = data["mo"][:, n_core:n_core + len(occ)] @ u
        w, v = np.linalg.eigh(ref.intor("int1e_ovlp"))
        weight = (v / w**0.5 @ v.T @ gto.intor_cross("int1e_ovlp", ref, mol) @ active)**2
        shells = np.array([f"{atom} {shell}" for _, atom, shell, _ in ref.ao_labels(fmt=None)])
        print(f"{name}  E = {float(data['e']):.7f} Ha")
        for i in reversed(range(len(occ))):
            parts = sorted(((weight[shells == s, i].sum(), s) for s in set(shells)), reverse=True)
            print(f"  {occ[i]:.4f}  " + "  ".join(f"{s} {100 * p:.0f}%" for p, s in parts if p > 0.05))
