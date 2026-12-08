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
psi0[idx([1, 1, 1, 1])] = 1.0
rho0 = np.outer(psi0, psi0.conj())
Mtot = lambda rho: sum(bond_burdens(rho, N))

# scan gamma to find the calibration matching Claude's measured
# decay: M(10) ~ 0.035 from M(0) = 2, factor ~19 per 10 units
for gamma in (1.0, 0.5, 0.25, 0.125):
    Lsup = lindblad_superop(N, gamma=gamma)
    ts, Ms = [], []
    for t, rho in evolve(Lsup, rho0, 20.0, dt=0.25, sample=1.0):
        ts.append(t)
        Ms.append(Mtot(rho))
    ts = np.array(ts)
    Ms = np.array(Ms)
    m10 = Ms[np.argmin(abs(ts - 10))]
    m20 = Ms[np.argmin(abs(ts - 20))]
    f = m20 / m10 if abs(m10) > 1e-12 else float('nan')
    print(f"gamma={gamma:5.3f}: M(10)={m10:9.3e}  M(20)={m20:9.3e}  "
          f"factor 10->20: {f:6.2f}  rate {np.log(abs(f))/10:.3f}")
print("target (Claude): M(10)=0.035, factor ~19, rate ~0.29")
