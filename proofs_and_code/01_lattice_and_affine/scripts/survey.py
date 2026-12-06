# -*- coding: utf-8 -*-
"""Seeded two-electron survey. Floating-point exploration, not a sign certificate.
The weak coefficient is evaluated in orbital coordinates. For finite coupling
we solve the site-density equations in the full symmetric two-particle space.
Run: python scripts/survey.py  (from any directory using the script path).
"""
import os
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
from pathlib import Path
import json
from itertools import combinations_with_replacement
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import root, least_squares

SEED = 260911
OUT = Path(__file__).resolve().parents[1] / 'results'
KINDS = ('signed', 'stoquastic', 'tree')
FAMILIES = ('hubbard', 'gram', 'euclidean', 'zero_onsite_control')


def sample(rng, size, kind):
    a = rng.normal(size=(size, size))
    if kind == 'signed':
        t = (a + a.T) / 2
    else:
        t = -np.abs(a + a.T) / 2
        if kind == 'tree':
            t.fill(0)
            for i in range(1, size):
                j = rng.integers(i)
                t[i,j] = t[j,i] = -rng.uniform(.2,1.5)
        np.fill_diagonal(t, rng.normal(scale=.4, size=size))
    orbitals = eigh(t)
    gram = rng.uniform(size=(size, size))
    points = rng.normal(size=(size, 3))
    distances = np.linalg.norm(points[:,None]-points[None,:], axis=-1)
    off = np.divide(1., distances, out=np.zeros_like(distances), where=(distances > 0))
    # A finite on-site completion, strictly positive definite by diagonal dominance.
    euclidean = off + np.diag(off.sum(axis=1) + .1)
    return t, orbitals, (np.diag(rng.uniform(.5,2,size)), gram @ gram.T, euclidean, off)


def weak(orb, u):
    e, q = orb
    phi = q[:,0]
    p = phi**2
    b = u @ p
    c = u - b[:,None] - b[None,:] + p@b
    src = phi[:,None] * c * phi[None,:]
    bq = q[:,1:]
    gap = e[1:]-e[0]
    y = bq @ ((bq.T @ src @ bq) / (gap[:,None]+gap[None,:])) @ bq.T
    return float(np.sum(c*y*y))


def finite(t, u, p):
    n = len(p)
    pairs = list(combinations_with_replacement(range(n), 2))
    basis = np.zeros((n*n,len(pairs)))
    density = np.zeros((len(pairs), n))
    for r,(i,j) in enumerate(pairs):
        basis[n*i+j,r] = basis[n*j+i,r] = 1 if i == j else 1/np.sqrt(2)
        density[r,i] += 1
        density[r,j] += 1
    k = basis.T @ (np.kron(t,np.eye(n))+np.kron(np.eye(n),t)) @ basis
    vdiag = np.array([u[i,j] for i,j in pairs])
    target = 2*p
    v = np.zeros(n-1)
    energies, gaps, errors = [], [], []
    for l in np.linspace(0,1,9):
        def eval_at(w):
            e, q = eigh(k + np.diag(l*vdiag + density[:,:-1] @ w))
            obs = q[:,0]**2 @ density
            overlap = (q[:,1:].T*q[:,0]) @ density[:,:-1]
            hess = -2 * (overlap.T / np.maximum(e[1:]-e[0],1e-15)) @ overlap
            return obs[:-1]-target[:-1], hess, e, obs
        if l:
            sol = root(lambda w: eval_at(w)[:2], v, jac=True, tol=1e-11)
            if np.max(np.abs(eval_at(sol.x)[0])) > 1e-9:
                sol = least_squares(lambda w: eval_at(w)[0], v,
                                    jac=lambda w: eval_at(w)[1], gtol=1e-14,
                                    xtol=1e-14, ftol=1e-14, max_nfev=200)
            v = sol.x
        _, _, e, obs = eval_at(v)
        err = float(np.max(np.abs(obs-target)))
        if err > 2e-9 or e[1]-e[0] < 1e-9:
            return None
        energies.append(float(e[0] - target[:-1] @ v))
        gaps.append(float(e[1]-e[0])); errors.append(err)
    return np.diff(energies,n=3), max(errors), min(gaps)


def main():
    rng = np.random.default_rng(SEED)
    table = []
    for n in range(3,7):
        for kind in KINDS:
            data = {label: [] for label in FAMILIES}
            curves = {label: [] for label in FAMILIES}
            for rep in range(128):
                t, orb, matrices = sample(rng, n, kind)
                for label,u in zip(FAMILIES, matrices):
                    data[label].append(weak(orb,u))
                    if rep < 8:
                        curves[label].append(finite(t,u,orb[1][:,0]**2))
            for label in FAMILIES:
                a = np.array(data[label]); cv = [c for c in curves[label] if c is not None]
                ds = np.stack([c[0] for c in cv]) if cv else np.empty((0,6))
                table.append(dict(M=n,T=kind,V=label,weak=len(a),weak_min=float(a.min()),
                    weak_max=float(a.max()),weak_neg=int(sum(a < -1e-10)),finite_attempt=8,
                    finite_accepted=len(cv),cells=int(ds.size), negative_cells=int((ds < -1e-8).sum()),
                    positive_cells=int((ds > 1e-8).sum()),
                    mixed_curves=int(((ds.min(axis=1)<-1e-8)&(ds.max(axis=1)>1e-8)).sum()),
                    maximum_density_error=max((c[1] for c in cv),default=None),
                    minimum_gap=min((c[2] for c in cv),default=None)))
    report = dict(seed=SEED,numpy=np.__version__,weak_threshold=1e-10,cell_threshold=1e-8,
                  h=.125,weak_draws_per_case=128,finite_draws_per_case=8,groups=table)
    (OUT/'survey.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    for label in FAMILIES:
        rows = [r for r in table if r['V'] == label]
        print(label, {k:sum(r[k] for r in rows) for k in ('weak','weak_neg','finite_accepted','cells','negative_cells','mixed_curves')})

if __name__ == '__main__':
    main()
