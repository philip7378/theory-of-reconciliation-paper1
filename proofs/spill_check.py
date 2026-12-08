import sys
from pathlib import Path
sys.argv = ['x']
_HERE = Path(__file__).resolve().parent
src = (_HERE / 'verify_needle_front.py').read_text().split("if __name__")[0]
src = src.replace('HERE = Path(__file__).resolve().parent', f'HERE = Path({str(_HERE)!r})')
exec(src)
import numpy as np

# ENGINE SPILLOVER CHECK: state with bond 0 violated, bond 1 in
# kernel; measure d<P_1>/dt and the bond-0 jump rate at t=0+.
# Theorem (S2c): ratio in {7/36, 1/2} on ker(P_1) \ K_3.
N = 6
gamma = 0.25
Pk = kernel_projector(N - 1, 1, N)
P0 = emb(P2, 0, N)
rho0 = (Pk @ P0 @ Pk)
rho0 = rho0 / np.trace(rho0).real
print("init burdens:", np.round(bond_burdens(rho0, N), 6))

Lsup = lindblad_superop(N, gamma=gamma)
D = 3 ** N
v0 = rho0.reshape(D * D)
# one tiny step
import scipy.sparse.linalg as spla
dt = 1e-3
v1 = spla.expm_multiply(dt * Lsup, v0)
dvec = (v1 - v0) / dt
rho1 = dvec.reshape(D, D)
dP = [float(np.real(np.trace(emb(P2, b, N) @ rho1)))
      for b in range(N - 1)]
print("d<P_b>/dt at t=0+:", np.round(dP, 6))
# bond-0 departure rate: -d<P_0>/dt contributions from D_0 alone.
# Total jump rate on bond 0 = gamma * <P_0> (idempotent anchor:
# sum_q L_q^dag L_q = P_0 ... check that identity here!)
Lsum = sum(L.conj().T @ L for L in Ls9)
print("sum_q L_q^dag L_q == P2 ?",
      float(np.abs(Lsum - P2).max()))
# so the total departure flux from ran(P_0) is gamma*<P_0>; the
# spillover ratio is d<P_1>/dt / (gamma*<P_0>) at t=0+
b0 = bond_burdens(rho0, N)
ratio = dP[1] / (gamma * b0[0])
print(f"spillover ratio dP1/dt / (gamma*<P_0>): {ratio:.4f}")
print("theorem range: [7/36, 1/2] =", 7/36, 0.5)
# also the net dP0 (departure minus return)
print(f"net d<P_0>/dt: {dP[0]:.4f}  (gamma*<P_0> = {gamma*b0[0]:.4f})")
