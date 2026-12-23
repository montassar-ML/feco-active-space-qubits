import math
E = {}
for m in (3, 5):
    out = open(f"feco_m{m}.out").read()
    done = "GEOMETRY OPTIMIZATION COMPLETED" in out
    E[m] = float([l for l in out.splitlines() if "ENERGY| Total FORCE_EVAL" in l][-1].split()[-1])
    s2 = [l for l in out.splitlines() if "single determinant S**2" in l]
    s2 = s2[-1].split(":")[-1].split() if s2 else ["?", "?"]
    xyz = [l.split() for l in open(f"feco_m{m}-pos-1.xyz").read().strip().splitlines()[-3:]]
    fe, c, o = [tuple(map(float, a[1:4])) for a in xyz]
    print(f"multiplicity {m}: E = {E[m]:.6f} Ha  Fe-C {math.dist(fe, c):.3f} A  C-O {math.dist(c, o):.3f} A"
          f"  S2 {s2[1]} (ideal {s2[0]})  optimised: {done}")
gap = E[5] - E[3]
print(f"PBE gap, quintet minus triplet: {gap*219474.63:.0f} cm-1 = {gap*27.2114:.3f} eV")
print("Experiment: 1135 +/- 25 cm-1 (doi:10.1063/1.464580). A positive gap means that the triplet is lower.")
