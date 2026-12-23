# How many qubits does an iron–CO bond need?

![Graphical abstract: two spin states, four active spaces, four methods, and the two main results](results/graphical_abstract.png)

> **Status:** the last calculations with 28 qubits are not finished. Their places say "not finished", and the gap plots stop at 24 qubits.

**Question.** FeCO is the smallest model of CO on iron, the chemistry behind metal dusting corrosion. In experiment its triplet ground state lies 1135 ± 25 cm⁻¹ (0.14 eV) below the quintet [1]. How many qubits are needed to get this small gap right, and do simulated quantum algorithms solve the problem?

**Answer.** Qubits alone are not enough here. Even with 28 qubits, the exact solution of the active space puts the wrong state lowest. The electrons outside the active space have to be added with a classical method (NEVPT2). Then the order is right from 20 qubits, but the gap still depends on the basis set.

This project shows no quantum advantage. Every active space is solved exactly on a classical computer, and a classical selected CI beats both quantum algorithms at the larger sizes.

![Gap against the number of qubits](results/gap.png)

*Gap between the quintet and the triplet. A positive value means that the triplet is lower, as in experiment. Dashed lines: smaller basis. Solid lines: larger basis. The points for 28 qubits will be added.*

## Results

### The spin gap

Quintet minus triplet, in cm⁻¹. Experiment: 1135 ± 25.

| Method | cc-pVDZ-DK | cc-pVTZ-DK |
|---|---|---|
| Active space, 12 qubits | −7765 | −7765 |
| Active space, 20 qubits | −4043 | −4068 |
| Active space, 24 qubits | −2898 | −2934 |
| Active space, 28 qubits | −2326 | not finished |
| 12 qubits + NEVPT2 | −409 | −29 |
| 20 qubits + NEVPT2 | 1609 | 2335 |
| 24 qubits + NEVPT2 | 1801 | 2385 |
| 28 qubits + NEVPT2 | 1321 | not finished |
| CCSD(T) | −331 | 202 |

DFT with the PBE functional gives 2489 cm⁻¹ (CP2K, a different basis set).

| Qubits | Active space | Orbitals | Exact problem size (triplet) |
|---|---|---|---|
| 12 | 8 electrons, 6 orbitals | Fe 3d, 4s | 120 |
| 20 | 12 electrons, 10 orbitals | + CO π and π* | 30,240 |
| 24 | 16 electrons, 12 orbitals | + two CO σ orbitals | 174,240 |
| 28 | 18 electrons, 14 orbitals | all valence orbitals | 3,006,003 |

- **The space matters more than the number of qubits.** At 28 qubits, CASSCF exchanged the full O 2s orbital of the triplet for a core orbital of iron (3p, 3s). This lowers the CASSCF energy by only 0.06 mHa in the smaller basis, but it moves the NEVPT2 energy by 10 mHa. The two states are then not treated equally, and the NEVPT2 gap changes from 1321 to −936 cm⁻¹. The script finds such spaces and does not use them. The files `active_dz.txt` and `active_tz.txt` still hold the older output with those spaces; `nevpt2_check.txt` holds the corrected triplet energy.
- **No method here is accurate for the right reason.** The results lie on both sides of experiment, and a larger basis moves NEVPT2 further from it. One value close to 1135 cm⁻¹ can be a coincidence.

### The quantum algorithms

The active-space problems were also solved with two quantum algorithms on a simulator. Errors are against the exact energy of the same active space. Chemical accuracy is 1.6 mHa (1 kcal/mol).

![Errors of the quantum and classical methods](results/quantum_errors.png)

*24 qubits, cc-pVTZ-DK.*

Best errors in mHa, cc-pVTZ-DK. SQD includes the runs with 1% bit flips. Selected CI used larger subspaces than SQD (the figure above compares them by size):

| Method | 12 qubits | 20 qubits | 24 qubits | 28 qubits |
|---|---|---|---|---|
| VQE, one layer, triplet | 0.5 | 22.0 | not run | not run |
| VQE, one layer, quintet | 0.0 | 10.8 | not run | not run |
| SQD, triplet | not run | 7.6 | 15.8 | not finished |
| SQD, quintet | not run | 9.1 | 10.3 | not finished |
| Selected CI (classical), triplet | not run | 0.9 | 1.6 | not finished |
| Selected CI (classical), quintet | not run | 0.5 | 0.7 | not finished |

- **VQE** (variational quantum eigensolver) looks perfect at 12 qubits, but that test is easy: the circuit has 222 angles for only 120 states. At 20 qubits it has 610 angles for 30,240 states, and the error is far above chemical accuracy.
- **SQD** (sample-based quantum diagonalization) samples configurations from a circuit and then diagonalizes in their subspace. A perfect circuit repeats the same few configurations (175 different bitstrings in 100,000 samples for the 24-qubit triplet), so the error stops falling. Random bit flips of 1% add new configurations and lower the error.
- **The circuit does carry information.** With random bitstrings, the error at 24 qubits is above 60 mHa, even with much larger subspaces.
- **Selected CI wins at the end.** For the triplet with fewer than about 1,000 configurations, the perfect circuit is slightly better than selected CI. But only selected CI keeps improving, and it takes about a second.
- **A good gap can hide large errors.** One VQE pair at 20 qubits gives −3629 cm⁻¹ against −4068 exactly, only because the errors of the two states (22 and 24 mHa) nearly cancel. The other pairs are wrong by 1900 to 3100 cm⁻¹.

## Method

1. **Geometry.** PBE optimization of both states in CP2K. Fe–C is 1.690 Å in the triplet and 1.855 Å in the quintet.
2. **Reference.** CCSD(T) in PySCF, from the lowest stable Hartree–Fock solution of 16 (triplet) and 4 (quintet) starting guesses. Scalar relativistic effects are included (X2C).
3. **Active spaces.** The orbitals are chosen by their overlap with atomic orbitals, with the same size for both states. CASSCF optimizes them and solves the space exactly. NEVPT2 adds the other electrons.
4. **VQE.** A unitary cluster Jastrow (UCJ) circuit in ffsim, with three random starts, the linear method as optimizer (at most 100 steps) and a small penalty that keeps the spin correct.
5. **SQD.** A UCJ circuit with two layers and angles from CCSD, 100,000 samples, and qiskit-addon-sqd. It is repeated with 1% random bit flips, and with random bitstrings as a control.
6. **Selected CI.** The classical control from PySCF, with four cutoffs.

## Limits

- No real quantum hardware was used. The bit flips are a simple model of noise, not a model of a device. The circuits connect all pairs of orbitals, so on a real device they would be deep.
- The experimental gap is compared with electronic energies. Zero-point vibration is not included.
- The CCSD(T) reference starts from a Hartree–Fock triplet with strong spin mixing (S² = 3.75 instead of 2), so it is not a reliable answer for this molecule.
- The 20-qubit VQE runs probably stopped at the limit of 100 steps. More steps could lower the error.
- FeCO is a molecule of three atoms. It says nothing directly about CO on an iron surface.

## Run it

```bash
conda env create -f environment.yml
conda activate feco-qubits
pytest                                                      # small checks, about one minute
python src/make_figures.py                                  # both figures from results/
python src/make_abstract.py                                 # graphical abstract from results/

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1   # the scripts share the CPU cores themselves
cd results                                                  # the scripts read and write here
bash ../src/run_cp2k.sh                                     # geometries, needs CP2K
python ../src/feco_abinitio.py cc-pvtz-dk                   # CCSD(T)
python ../src/feco_active_space.py cc-pvtz-dk 12 20 24 28   # active spaces
python ../src/feco_quantum.py vqe cc-pvtz-dk 20             # VQE
python ../src/feco_quantum.py sqd cc-pvtz-dk 24             # SQD and selected CI
```

The 12-qubit space takes about a minute on a laptop. The full calculations ran on a cloud machine with 104 CPU cores. There, the 28-qubit space took about half an hour, and VQE with 20 qubits took almost an hour, for each basis set.

| File | What it does |
|---|---|
| `src/run_cp2k.sh`, `src/gap.py` | PBE geometries and gap |
| `src/feco_abinitio.py` | Hartree–Fock and CCSD(T) |
| `src/feco_active_space.py` | active spaces, CASSCF and NEVPT2 |
| `src/feco_orbitals.py` | lists the orbitals inside each active space |
| `src/feco_quantum.py` | VQE, SQD and selected CI |
| `src/make_figures.py`, `src/make_abstract.py` | the two figures and the graphical abstract |
| `results/` | geometries, printed outputs, tables and figures |

## References

1. P. W. Villalta and D. G. Leopold, *J. Chem. Phys.* 98, 7730 (1993). [doi:10.1063/1.464580](https://doi.org/10.1063/1.464580)
2. J. Robledo-Moreno et al., *Sci. Adv.* 11, eadu9991 (2025), the SQD method. [doi:10.1126/sciadv.adu9991](https://doi.org/10.1126/sciadv.adu9991)
3. P. Reinholdt et al., *J. Chem. Theory Comput.* 21, 6811 (2025), SQD compared with classical selected CI. [doi:10.1021/acs.jctc.5c00375](https://doi.org/10.1021/acs.jctc.5c00375)
4. C. Angeli et al., *J. Chem. Phys.* 117, 9138 (2002), NEVPT2. [doi:10.1063/1.1515317](https://doi.org/10.1063/1.1515317)

Montassar T. Bouzidi
