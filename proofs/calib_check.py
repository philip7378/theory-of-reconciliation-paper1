import sys
from pathlib import Path
sys.argv = ['x']
_HERE = Path(__file__).resolve().parent
src = (_HERE / 'verify_needle_front.py').read_text().split("if __name__")[0]
src = src.replace('HERE = Path(__file__).resolve().parent', f'HERE = Path({str(_HERE)!r})')
exec(src)
import numpy as np

N = 4
D = 3 ** N


def idx(digits):
    i = 0
    for d in digits:
        i = 3 * i + d
    return i


psi0 = np.zeros(D, dtype=complex)
psi0[idx([1, 1, 1, 1])] = 1.0          # all m=0 ("|0000>")
rho0 = np.outer(psi0, psi0.conj())
Lsup = lindblad_superop(N)
Mtot = lambda rho: sum(bond_burdens(rho, N))
print("M(0) =", round(Mtot(rho0), 6))
ts, Ms = [], []
for t, rho in evolve(Lsup, rho0, 30.0, dt=0.25, sample=1.0):
    ts.append(t)
    Ms.append(Mtot(rho))
ts = np.array(ts)
Ms = np.array(Ms)
for t in (10, 20, 30):
    print(f"M({t}) = {Ms[np.argmin(abs(ts-t))]:.3e}")
f1 = Ms[np.argmin(abs(ts - 10))] / Ms[0]
f2 = Ms[np.argmin(abs(ts - 20))] / Ms[np.argmin(abs(ts - 10))]
f3 = Ms[np.argmin(abs(ts - 30))] / Ms[np.argmin(abs(ts - 20))]
print(f"factor 0->10: {f1:.2f}, 10->20: {f2:.2f}, 20->30: {f3:.2f}")
print(f"rates: {np.log(f1)/10:.3f}, {np.log(f2)/10:.3f}, "
      f"{np.log(f3)/10:.3f}")
print("Claude's independent measurement: factor ~19/10u, rate ~0.29")

Pk = kernel_projector(N - 1, 1, N)
P0 = emb(P2, 0, N)
for name, M in [("P0 Pk P0", P0 @ Pk @ P0), ("Pk P0 Pk", Pk @ P0 @ Pk)]:
    rho = M / np.trace(M).real
    b = bond_burdens(rho, N)
    print(f"{name}: burdens {np.round(b, 6)}, min eig "
          f"{np.linalg.eigvalsh(rho).real.min():.2e}")
