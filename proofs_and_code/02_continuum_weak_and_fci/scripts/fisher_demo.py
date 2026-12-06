import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
from scipy.special import erf, softmax
from numpy.polynomial.hermite import hermgauss
import json,sys

alpha, L, h = 3., .8433667325, 1.2
centers = np.array([[1,0,-h/2],[-1,0,-h/2],[0,1,h/2],[0,-1,h/2]])
radius2 = centers[0]@centers[0]
site = np.arange(4); same = np.equal.outer(site,site)
orbit = np.where(same,0,np.where(np.equal.outer(site//2,site//2),1,2))
groups = np.array([np.asarray(orbit==k,dtype=float)/np.sum(orbit==k) for k in range(3)])
U=np.array([2*np.sqrt(alpha/np.pi),erf(2*np.sqrt(alpha))/2,
            erf(np.sqrt((2+h*h)*alpha))/np.sqrt(2+h*h)])/L
B=4*(alpha/L)**2

def setup(n):
    t, w=hermgauss(n)
    g=np.stack(np.meshgrid(t,t,t,indexing='ij'),axis=-1).reshape(-1,3)/np.sqrt(2*alpha)
    sw=np.einsum('a,b,c->abc',w,w,w).ravel()/np.pi**1.5
    def posterior(j):
        z=g+centers[j];return 4*softmax(4*alpha*z@centers.T,axis=1)
    x=posterior(0); D=[]; M=[];weights=[]
    for j,prob in ((0,.25),(1,.25),(2,.5)):
        y=posterior(j); d=[];m=[]
        for group in groups:
            d.append((x@group@y.T).ravel())
            m.append(np.stack([((x*centers[:,k])@group@y.T).ravel() for k in range(3)]))
        D.append(np.stack(d));M.append(np.stack(m));weights.append((prob*sw[:,None]*sw).ravel())
    D=np.ascontiguousarray(np.concatenate(D,axis=-1));M=np.ascontiguousarray(np.concatenate(M,axis=-1)); weights=np.concatenate(weights)
    # E_{m*m} mean_c^2 weighted by P/(m*m). Group quadrature exploits transitivity.
    def value_grad(p):
        den=p@D; num=np.einsum('i,icn->cn',p,M,optimize=True); mean=num/np.maximum(den,1e-305)
        shifted=np.sum(mean*num,axis=0); sq=np.sum(mean**2,axis=0)
        v=3*alpha/L**2-B*(radius2-weights@shifted)
        grad=B*(2*np.einsum('cn,icn,n->i',mean,M,weights,optimize=True)-D@(weights*sq))
        return v,grad
    return value_grad

def run(n):
    vgrad=setup(n);x=np.array([.25,.25,.5]);E=[];rows=[]
    for l in np.arange(1,6)/8:
        def fg(p):
            a,b=vgrad(p);return a+l*(U@p),b+l*U
        fit=minimize(fg,x,jac=True,method='SLSQP',bounds=[(0,1)]*3,
            constraints=[dict(type='eq',fun=lambda p: p.sum()-1,jac=lambda p:np.ones(3))],
            options=dict(ftol=2e-13,maxiter=60)); x=fit.x; y,g0=fg(x); E.append(float(y))
        rows.append(dict(p=x.tolist(),E=y,gap=float(g0@x-g0.min()),ok=bool(fit.success)))
    return dict(order=n,rows=rows,cells=np.diff(E,n=3).tolist())
if __name__=='__main__':
    print(json.dumps([run(int(n)) for n in sys.argv[1:]],indent=2))
