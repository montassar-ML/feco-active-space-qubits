#!/bin/bash
# FeCO, PBE: optimise the triplet and the quintet, then print the energy gap.
NP=${NP:-16}                          # MPI processes; 3 atoms cannot use 104
export OMP_NUM_THREADS=1
CP2K=${CP2K:-$(command -v cp2k.psmp || command -v cp2k.popt || command -v cp2k)}
[ -z "$CP2K" ] && { echo "CP2K not found: load it first, or set CP2K=/path/to/cp2k.psmp"; exit 1; }
echo "Using $CP2K with $NP processes"

for M in ${STATES:-3 5}; do
[ $M = 3 ] && FEC=1.727 || FEC=1.830   # starting Fe-C distance in angstrom
ZC=$(awk "BEGIN{print 4.5+$FEC}"); ZO=$(awk "BEGIN{print 4.5+$FEC+1.159}")
cat > feco_m$M.inp <<INP
&GLOBAL
  PROJECT feco_m$M
  RUN_TYPE GEO_OPT
  PRINT_LEVEL MEDIUM
&END GLOBAL
&MOTION
  &GEO_OPT
    OPTIMIZER BFGS
    MAX_ITER 50
  &END GEO_OPT
&END MOTION
&FORCE_EVAL
  METHOD Quickstep
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    MULTIPLICITY $M
    UKS T
    &MGRID
      CUTOFF 600
      REL_CUTOFF 60
    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-12
    &END QS
    &POISSON
      PERIODIC NONE
      POISSON_SOLVER MT
    &END POISSON
    &SCF
      SCF_GUESS ATOMIC
      EPS_SCF 1.0E-5
      MAX_SCF 40
      &OT
        MINIMIZER DIIS
        PRECONDITIONER FULL_ALL
        ENERGY_GAP 0.05
      &END OT
      &OUTER_SCF
        EPS_SCF 1.0E-5
        MAX_SCF 20
      &END OUTER_SCF
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
      ABC 10.0 10.0 12.0
      PERIODIC NONE
    &END CELL
    &COORD
      Fe 5.0 5.0 4.5
      C  5.0 5.0 $ZC
      O  5.0 5.0 $ZO
    &END COORD
    &KIND Fe
      BASIS_SET DZVP-MOLOPT-SR-GTH
      POTENTIAL GTH-PBE-q16
    &END KIND
    &KIND C
      BASIS_SET DZVP-MOLOPT-SR-GTH
      POTENTIAL GTH-PBE-q4
    &END KIND
    &KIND O
      BASIS_SET DZVP-MOLOPT-SR-GTH
      POTENTIAL GTH-PBE-q6
    &END KIND
  &END SUBSYS
&END FORCE_EVAL
INP
echo "Running multiplicity $M ..."
rm -f feco_m$M.out feco_m$M-pos-1.xyz feco_m$M-RESTART.wfn*
mpirun -np $NP $CP2K -i feco_m$M.inp -o feco_m$M.out
done
python3 "$(dirname "$0")/gap.py" | tee gap_pbe.txt
