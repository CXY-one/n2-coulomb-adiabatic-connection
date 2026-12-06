"""Independent site-basis check of the three-site affine singlet; no site symmetry assumed."""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize


def main():
    rng = np.random.default_rng(20261126)
    c = np.array([1.,0,0]); a = np.array([0,1,-1])/np.sqrt(2); b = np.array([0,1,1])/np.sqrt(2)
    orbitals = (c,a,b)
    basis = np.stack([np.outer(x,y).ravel() if i==j else ((np.outer(x,y)+np.outer(y,x))/np.sqrt(2)).ravel()
                      for i,j in ((0,0),(1,1),(2,2),(0,1),(0,2),(1,2)) for x,y in [(orbitals[i],orbitals[j])]],axis=1)
    k = basis.T @ (np.kron(np.outer(a,a),np.eye(3))+np.kron(np.eye(3),np.outer(a,a))) @ basis
    v = np.eye(6); v[0,1] = v[1,0] = -1
    ns = []
    for i in range(3):
        proj = np.diag(np.eye(3)[i]); ns.append(basis.T @ (np.kron(proj,np.eye(3))+np.kron(np.eye(3),proj)) @ basis)
    constraints = [dict(type='eq',fun=lambda y,mat=q,r=n: y@mat@y-r,
                        jac=lambda y,mat=q: 2*mat@y)
                   for q,n in zip([np.eye(6)]+ns[:2],[1,1,.5])]
    rows = []
    for l in np.arange(9)/8:
        h = k+l*v; support = h+l*l/4*ns[0]; eigs = eigh(support,eigvals_only=True)
        z = np.array([1,l/2,np.sqrt(1-l*l/4),0,0,0])/np.sqrt(2.)
        exact = l-l*l/4
        assert abs(z@h@z-exact)<1e-13 and max(abs(z@n@z-d) for n,d in zip(ns,[1,.5,.5]))<1e-13
        assert abs(eigs[0]-l)<1e-13
        minima = []
        for _ in range(16):
            z0 = rng.normal(size=6); z0 /= np.linalg.norm(z0)
            r = minimize(lambda y: y@h@y,z0,jac=lambda y: 2*h@y,constraints=constraints,
                         method='SLSQP',options=dict(ftol=1e-12,maxiter=300))
            if r.success:
                minima.append(float(r.fun))
        assert minima and abs(min(minima)-exact)<1e-7
        rows.append(dict(coupling=l,levy=exact,search_min=min(minima),successful_starts=len(minima)))
    out=Path(__file__).resolve().parents[1]/'results'/'affine_check.json'
    out.write_text(json.dumps(rows,indent=2)+'\n',encoding='utf-8');print('affine site-basis checks and 9 multistart searches passed')

if __name__=='__main__':
    main()
