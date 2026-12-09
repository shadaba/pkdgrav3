"""Isolated equilibrium Hernquist halo (isotropic, Hernquist 1990 distribution function) as tipsy.

python make_hernquist.py OUT.std [N] [M_1e10Msun] [a_kpc] [rmax_over_a] [seed]
Code units (use dKpcUnit = 1, dMsolUnit = 1e10 in pkdgrav3): G = 1, length 1 kpc, mass 1e10 Msun,
velocity sqrt(G 1e10 Msun / kpc) = 207.4 km/s, time 4.715 Myr.
  rho(r) = M a / (2 pi r (r + a)^3),  M(<r) = M r^2 / (r + a)^2,  Psi(r) = G M / (r + a)
Radii: inverse of M(<r)/M(<rmax). Speeds: rejection sampling of p(v) ~ v^2 f(Psi - v^2/2) with the
analytic f(E) (Hernquist 1990, eq. 17) of the untruncated halo. The halo is centred on the origin with
zero net momentum.
"""
import sys, math
import numpy as np
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..'))
from sidm_tipsy import write_tipsy_dark

def hernquist_f(eps, M=1.0, a=1.0, G=1.0):
    """Isotropic DF of the Hernquist model; eps = -E > 0 (binding energy per unit mass)."""
    vg = math.sqrt(G * M / a)
    q = np.sqrt(np.clip(eps * a / (G * M), 0.0, 1.0 - 1e-15))
    pre = M / (8 * math.sqrt(2) * math.pi**3 * a**3 * vg**3) / (1 - q * q)**2.5
    return pre * (3 * np.arcsin(q) + q * np.sqrt(1 - q * q) * (1 - 2 * q * q) * (8 * q**4 - 8 * q * q - 3))

def sample(N, M=1.0, a=2.0, rmax_over_a=100.0, seed=1):
    rng = np.random.default_rng(seed)
    rmax = rmax_over_a * a
    fmax = rmax**2 / (rmax + a)**2
    u = rng.uniform(0, fmax, N)
    s = np.sqrt(u)
    r = a * s / (1 - s)                       # inverts M(<r)/M = r^2/(r+a)^2
    pos = r[:, None] * isotropic(rng, N)
    psi = M / (r + a)
    vesc = np.sqrt(2 * psi)
    v = np.empty(N)
    todo = np.arange(N)
    # envelope: g(x) = x^2 f(psi (1 - x^2)) for x = v/vesc in [0,1]; bound it per particle on a grid
    xg = np.linspace(0, 1, 201)[1:-1]
    gmax = np.max(xg[None, :]**2 * hernquist_f(psi[:, None] * (1 - xg[None, :]**2), M, a), axis=1) * 1.1
    while todo.size:
        x = rng.uniform(0, 1, todo.size)
        g = x * x * hernquist_f(psi[todo] * (1 - x * x), M, a)
        acc = rng.uniform(0, 1, todo.size) * gmax[todo] < g
        v[todo[acc]] = x[acc] * vesc[todo[acc]]
        todo = todo[~acc]
    vel = v[:, None] * isotropic(rng, N)
    pos -= pos.mean(0); vel -= vel.mean(0)
    return pos, vel

def isotropic(rng, N):
    u = rng.normal(size=(N, 3))
    return u / np.linalg.norm(u, axis=1)[:, None]

if __name__ == '__main__':
    out = sys.argv[1]
    N = int(float(sys.argv[2])) if len(sys.argv) > 2 else 100000
    M = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    a = float(sys.argv[4]) if len(sys.argv) > 4 else 2.0
    rmax = float(sys.argv[5]) if len(sys.argv) > 5 else 100.0
    seed = int(sys.argv[6]) if len(sys.argv) > 6 else 1
    pos, vel = sample(N, M, a, rmax, seed)
    mtot = M * (rmax * a)**2 / (rmax * a + a)**2
    write_tipsy_dark(out, pos.astype(np.float32), vel.astype(np.float32), np.float32(mtot / N), eps=0.0, time=0.0)
    print(f'wrote {out}: N = {N}, M(<{rmax:g} a) = {mtot:.4f} x 1e10 Msun, a = {a} kpc, '
          f'median r = {np.median(np.linalg.norm(pos, axis=1)):.3f} kpc (untruncated half-mass radius {a * (1 + math.sqrt(2)):.3f})')
