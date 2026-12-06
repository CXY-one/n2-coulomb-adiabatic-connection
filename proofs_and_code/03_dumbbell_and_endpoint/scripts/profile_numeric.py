"""Two separated conjugate dumbbells, compact C-infinity product densities.
Deterministic quadrature for the spectral and kinetic terms, stratified scrambled
Sobol estimates for the full 3-D bare Coulomb integral (including bridge pairs).
Each printed branch value encloses a continuum energy *by formula*: decimal
output itself is not a directed-rounding certificate. See NUMERICS.md.
"""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
import json
from pathlib import Path
from itertools import product
import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import expit, roots_legendre
from scipy.integrate import quad, cumulative_trapezoid
from scipy.stats import qmc


def bump(x):
    x = np.asarray(x, dtype=float)
    keep = abs(x) < 1
    out = np.zeros_like(x)
    out[keep] = np.exp(-x[keep]**2/(1-x[keep]**2))
    return out


def step(x):
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    out[x>=1] = 1
    keep = (x>0)&(x<1)
    out[keep] = expit(1/(1-x[keep])-1/x[keep])
    return out


C = quad(lambda t: float(bump(t)), -1, 1, epsabs=1e-13)[0]

def profile(r, eps):
    l = 1+2*r
    n = 2*r*C+eps*(2+3*r)
    a = 1-r
    def H(s): return step((1+2*r-abs(s))/r)
    def raw(s): return bump((s-1)/r)+bump((s+1)/r)+eps*H(s)
    grid=np.linspace(0,1,16385)
    primitive=cumulative_trapezoid(step(grid),grid,initial=0)
    M=a-r/2
    def uf(s):
        t=abs(s); h=np.clip((a-t)/r,0,1)
        tail=1-r*np.interp(h,grid,primitive)/M
        u=np.where(t<=a-r,t/M,tail)
        return np.sign(s)*u, step((a-t)/r)/M
    eta=eps*(2-r)/n
    # Two-endpoint anchoring, valid for every state including even functions
    # and arbitrary transverse excitations (see GAP.md). R <= 2n/eps.
    klow=1/(2*(np.sqrt(2*n/eps)/2+np.sqrt((1+4*r*r)/2))**2)
    return n,eta,klow,uf,raw


def integrate_axis(r, raw, n, order):
    bnd=np.array([-1-2*r,-1-r,-1,-1+r,-1+2*r,0,1-2*r,1-r,1,1+r,1+2*r])
    v,z=roots_legendre(order)
    coords=np.concatenate([(x+y)/2+(y-x)/2*v for x,y in zip(bnd,bnd[1:])]); w=np.concatenate([(y-x)/2*z for x,y in zip(bnd,bnd[1:])]); return coords,w*raw(coords)/n


def kinetic(r, raw, n, uf, order):
    s,p=integrate_axis(r,raw,n,order);u,du=uf(s)
    gu=np.sin(np.pi*u/2); cgu=np.cos(np.pi*u/2)
    ku=.5*(p@du**2)/(p@u**2)
    # Combine Eq. (T_sep) before dividing. Pairs on plateaux are handled by
    # zero derivative in x. Exclude them before the calculation, avoiding 0/0.
    active=du>0
    den=1-gu[active,None]*gu[None,:]; num=cgu[active,None]**2*gu[None,:]**2
    quot=np.divide(num,den,out=np.zeros_like(den),where=(den>0))
    dts=np.pi**2/16*((p[active]*du[active]**2)@(quot@p))
    return ku,dts,float(p@u**2),float(p@du**2)


def invcdf(grid, density):
    c=cumulative_trapezoid(density,grid,initial=0); c/=c[-1]
    k=np.r_[True,np.diff(c)>0]; return lambda u: np.interp(u,c[k],grid[k])


def coulomb(r,eps,n,uf,power,seeds):
    tab=np.linspace(-1,1,65537); local=invcdf(tab,bump(tab))
    tailtab=np.linspace(0,1,65537);tail=invcdf(tailtab,1-step(tailtab))
    def axial(u,i):
        if i!=2: return (-1 if i==0 else 1)+r*local(u)
        q=(u-.5)*(2+3*r); v=abs(q);
        return np.sign(q)*np.where(v<=1+r,v,1+r+r*tail(np.clip((v-1-r)/(r/2),0,1)))
    prob=np.array([r*C/n,r*C/n,eps*(2+3*r)/n]); vals=[]; ritz=[]
    for seed in seeds:
        sample=qmc.Sobol(6,scramble=True,seed=seed).random_base2(power)
        x=[axial(sample[:,0],i) for i in range(3)];y=[axial(sample[:,3],i) for i in range(3)]
        transverse=[r*local(sample[:,k]) for k in (1,2,4,5)];b,c,e,f=transverse
        G=[np.sin(np.pi*uf(s)[0]/2) for s in x]; J=[np.sin(np.pi*uf(s)[0]/2) for s in y]
        U=[uf(s)[0] for s in x]; W=[uf(s)[0] for s in y]
        D=V=0.; pair_entries=np.zeros(3)
        for i,j in product(range(3),repeat=2):
            cross=np.sqrt((x[i]-e)**2+(b-y[j])**2+(c-f-1)**2)
            D+=prob[i]*prob[j]*np.mean(1/cross)
            within=np.sqrt((x[i]-y[j])**2+(b-e)**2+(c-f)**2)
            ub=U[i]*W[j]; cij=prob[i]*prob[j]/within
            pair_entries+=np.array([np.mean(cij),np.mean(cij*ub),np.mean(cij*ub*ub)])
            if i<2 and j==i: continue  # same-end plateau has zero separated-trial probability
            V+=np.mean((1-G[i]*J[j])*cij)
        vals.append([D,V]); ritz.append(pair_entries.tolist())
    arr=np.array(vals);return dict(mean=arr.mean(axis=0).tolist(), replicate_spread=np.ptp(arr,axis=0).tolist(), per_seed=vals, sobol_power=power,ritz_coulomb=np.mean(ritz,axis=0).tolist(),ritz_coulomb_spread=np.ptp(ritz,axis=0).tolist())


def run(r,eps):
    n,eta,klow,uf,raw=profile(r,eps);kin=[kinetic(r,raw,n,uf,j) for j in (32,64,128)]
    hi,sep,u2,du2=kin[-1]; coul=coulomb(r,eps,n,uf,16,range(4));D,V=coul['mean']; X,I=1/np.sqrt(3),.5; scale=hi/(X-I)
    m=1/(2*np.sqrt((1+2*r)**2+2*r*r));M=1/(2*np.sqrt(3)*r)
    hard_cross=1/(np.sqrt(3)+2*np.sqrt(6)*r)
    hard_intracap=lambda lam : min(lam*D, klow*(1-2*np.sqrt(eta)-5*np.sqrt((D-m)/(M-m)))+lam*m)
    def fullbounds(lam):
        return max(0,min(lam*hard_cross,hard_intracap(lam))),min(lam*D,sep+lam*V)
    rows=[]
    for x in (0.,.5,1.,1.5,2.,3.):
        lam=x*scale;lo,up=fullbounds(lam)
        h00,h01,h11=coul['ritz_coulomb']
        ritz= eigvalsh(np.array([[lam*h00, lam*h01],[lam*h01,lam*h11+u2*du2]]),np.diag([1,u2**2]))[0]
        rows.append(dict(x=x,coupling=lam,AA_two_mode_ritz_upper=float(ritz),
            AA_upper=sep+lam*V,AA_lower=hard_intracap(lam),F_minus_TW_lower=lo,F_minus_TW_upper=up))
    def cell(step):
        v=[fullbounds(j*step*scale) for j in range(4)];return [
           sum(c*(row[0] if c>0 else row[1]) for c,row in zip([-1,3,-3,1],v))/hi,
           sum(c*(row[1] if c>0 else row[0]) for c,row in zip([-1,3,-3,1],v))/hi]
    return dict(radius=r,epsilon=eps,axis_normalization=n,bridge_plus_tails_mass=eta,
                gap_lower=klow,gap_rayleigh_upper=hi,kinetic_sep=sep,sep_over_gap_interval=[sep/hi,sep/klow],
                quadrature_gap_and_kinetic=kin,geometry=dict(m=m,M=M,cross_min=hard_cross),coulomb=coul,
                branch_energy_after_subtracting_TW=rows,cell_intervals_in_gap_upper_units=[cell(.5),cell(1.)])

if __name__=='__main__':
    report=[run(.02,3e-6),run(.0001,1e-11),run(1e-6,1e-14)]
    path=Path(__file__).resolve().parents[1]/'results'/'dumbbell_numeric.json'
    path.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    for d in report:
        print(d['radius'], d['gap_lower'],d['gap_rayleigh_upper'],d['sep_over_gap_interval'],d['coulomb']['mean'],d['cell_intervals_in_gap_upper_units'])
