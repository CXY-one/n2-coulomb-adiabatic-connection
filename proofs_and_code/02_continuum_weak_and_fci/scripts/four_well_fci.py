"""Three-dimensional D2d four-well, real s/p_z Gaussian basis, two-electron FCI.
Cartesian Gaussian product integrals and the Coulomb Hermite/Boys recurrence
are evaluated analytically. Distances below are in unscaled length units.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name] = '1'
from functools import lru_cache
from itertools import combinations_with_replacement
from dataclasses import dataclass
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigh
from scipy.special import hyp1f1


@dataclass(frozen=True)
class Orbital:
    center: tuple
    exponent: float
    z_power: int

    @property
    def norm(self):
        a = self.exponent
        return (2*a/np.pi)**.75 * ((4*a)**.5 if self.z_power else 1.)


def moments(degree, mu, precision):
    vals = [1.,mu]
    for k in range(2,degree+1):
        vals.append(mu*vals[-1]+(k-1)*vals[-2]/(2*precision))
    return np.array(vals[:degree+1])


def overlap(a,b,z_extra=0, mod=None):
    """Matrix element of exp[-sum gamma_d (x_d-C_d)^2]; optional extra (z-Bz)^k."""
    aa,bb = a.exponent,b.exponent
    A,B = np.asarray(a.center),np.asarray(b.center)
    gamma, C = (np.zeros(3),np.zeros(3)) if mod is None else mod
    precision = aa+bb+gamma
    P = (aa*A+bb*B+gamma*C)/precision
    pref = a.norm*b.norm * np.prod(np.sqrt(np.pi/precision)) * np.exp(-np.sum(aa*(A-P)**2+bb*(B-P)**2+gamma*(C-P)**2))
    pol = np.polynomial.polynomial.polymul(
        np.polynomial.polynomial.polypow([P[2]-A[2],1.],a.z_power),
        np.polynomial.polynomial.polypow([P[2]-B[2],1.],b.z_power+z_extra))
    return pref * (pol @ moments(len(pol)-1,0,precision[2]))


def kinetic(a,b):
    base = overlap(a,b)
    A,B = np.asarray(a.center),np.asarray(b.center)
    bb = b.exponent; p = a.exponent+bb; P=(a.exponent*A+bb*B)/p
    t_xy = base*(2*bb-2*bb**2*(np.sum((P[:2]-B[:2])**2)+1/p))
    t_z = bb*(2*b.z_power+1)*base - 2*bb**2*overlap(a,b,2)
    return t_xy+t_z


def pair_aux(a,b):
    A,B=np.asarray(a.center),np.asarray(b.center)
    p=a.exponent+b.exponent; P=(a.exponent*A+b.exponent*B)/p
    pref=a.norm*b.norm*np.exp(-a.exponent*b.exponent/p*np.sum((A-B)**2))
    coeff=np.array([1.])
    for z0, degree in [(A[2],a.z_power),(B[2],b.z_power)]:
        for _ in range(degree):
            out=np.zeros(len(coeff)+1)
            for j, value in enumerate(coeff):
                out[j+1]+=value/(2*p); out[j]+=(P[2]-z0)*value
                if j: out[j-1]+=j*value
            coeff=out
    return p,P,coeff*pref


def eri(left,right):
    p,P,c = left; q,Q,b = right
    rho=p*q/(p+q); displacement=P-Q; order=len(c)+len(b)-2
    n=np.arange(order+1); u=rho*float(displacement@displacement)
    # F_n(u) = integral_0^1 x^(2n) exp(-u*x虏) dx
    base=(-2*rho)**n*hyp1f1(n+.5,n+1.5,-u)/(2*n+1)
    @lru_cache(None)
    def herm(k, n):
        if k==0: return base[n]
        answer=displacement[2]*herm(k-1,n+1)
        if k>1: answer+=(k-1)*herm(k-2,n+1)
        return answer
    value=sum(c[j]*(-1)**k*b[k]*herm(j+k,0) for j in range(len(c)) for k in range(len(b)))
    return 2*np.pi**2.5/(p*q*np.sqrt(p+q))*value


def make_basis(R,h,alpha,beta):
    centers=[(R,0.,-h/2),(-R,0.,-h/2),(0.,R,h/2),(0.,-R,h/2)]
    return [Orbital(c,v,k) for v,k in [(alpha,0),(beta,1)] for c in centers]


def integrals(basis):
    centers=np.array([orb.center for orb in basis[:4]])
    R=centers[0,0]; h=-2*centers[0,2]; alpha=basis[0].exponent
    # V=-depth sum exp[-2 alpha |r-r_site|虏] + wall exp[-8 z虏/h虏].
    wells=[(np.full(3,2*alpha),c) for c in centers]
    barrier=(np.array([0.,0.,8./h**2]),np.zeros(3))
    n=len(basis); pairs=list(combinations_with_replacement(range(n),2))
    s=np.zeros((n,n)); k=s.copy(); w=s.copy(); wall=s.copy()
    for i,j in pairs:
        x,y=basis[i],basis[j]
        s[i,j]=s[j,i]=overlap(x,y); k[i,j]=k[j,i]=kinetic(x,y)
        w[i,j]=w[j,i]=sum(overlap(x,y,mod=mod) for mod in wells)
        wall[i,j]=wall[j,i]=overlap(x,y,mod=barrier)
    q=np.zeros((n,n,n,n)); aux=[pair_aux(basis[i],basis[j]) for i,j in pairs]
    for u,(i,j) in enumerate(pairs):
        for v in range(u+1):
            k1,k2=pairs[v]; val=eri(aux[u],aux[v])
            for a,b in ((i,j),(j,i)):
                for c,d in ((k1,k2),(k2,k1)):
                    q[a,b,c,d]=q[c,d,a,b]=val
    return s,k,w,wall,q


def lowdin(s):
    values, q=eigh(s)
    assert values[0]>1e-8
    return (q/np.sqrt(values))@q.T


def orth_eri(q,x):
    return np.einsum('abij,ac,bd,ie,jf->cdef',q,x,x,x,x,optimize=True)


def hamiltonians(h, g):
    m=len(h); pairs=list(combinations_with_replacement(range(m),2))
    b=np.zeros((m*m,len(pairs)))
    for j,(p,q) in enumerate(pairs):
        b[m*p+q,j]=b[m*q+p,j]=1 if p==q else 1/np.sqrt(2)
    one=b.T@(np.kron(h,np.eye(m))+np.kron(np.eye(m),h))@b
    two=b.T@g.transpose(0,2,1,3).reshape(m*m,m*m)@b
    return b,one,two


def scan_curves(data,depth, ratio=.004, target=.4):
    s,k,w,wall,g=data
    sl=np.s_[:4,:4]; x=lowdin(s[sl]); bare=x@(k[sl]-depth*w[sl])@x; zmat=x@wall[sl]@x
    # Tune wall such that t_X/t_I=ratio in the s-only L枚wdin basis.
    height=-(bare[0,2]-ratio*bare[0,1])/(zmat[0,2]-ratio*zmat[0,1]); h0=bare+height*zmat
    if height<=0 or h0[0,1]>=0: return None
    q=orth_eri(g[:4,:4,:4,:4],x)
    d,i,c = (q[0,0,j,j] for j in (0,1,2))
    if c<=i or d<=c: return None
    t=-h0[0,1]; scaling=4*t*((d+i)/2-c)/((c-i)*(d-c)*target)
    if scaling<=0: return None
    # r=L u, so kinetic and confining potential scale like 1/L虏, Coulomb like 1/L.
    he=(k-depth*w+height*wall)/scaling**2; g=g/scaling
    q/=scaling; t/=scaling**2
    hs=h0/scaling**2
    hdiag=np.zeros_like(q)
    for j in range(4):
        for a in range(4): hdiag[j,j,a,a]=q[j,j,a,a]
    x8=lowdin(s); v=orth_eri(g,x8)
    h8=x8@he@x8
    models=[hamiltonians(hs,hdiag),hamiltonians(hs,q),hamiltonians(h8,v)]
    lams=np.arange(1,6)/8
    states=[]; energies=[]
    for b,hmat,vmat in models:
        states.append([]); energies.append([])
        for lam in lams:
            e, vec=eigh(hmat+lam*vmat,subset_by_index=(0,0))
            energies[-1].append(e[0]); states[-1].append(vec[:,0])
    d3=np.diff(energies,n=3,axis=1)
    return dict(x8=x8, models=models, h8=h8, t=t, d3=d3, energies=energies,
                states=states, scaling=scaling, height=height, hs=hs, q=q, hdiag=hdiag)

def point_density_space(basis, transform):
    """Exact exponential keys (decimals regarded as rationals), graded polynomials in z.
    Return each generating local-potential matrix in the orthonormal basis; Gram
    independence of the density functions implies every linear combination is attainable.
    Per-family scale factors are removed; no radial quadrature or grid cutoff is used.
    """
    from fractions import Fraction
    frac=lambda v: Fraction(str(v))
    n=len(basis); keys={}; relative={}
    for i,j in combinations_with_replacement(range(n),2):
        a,b=basis[i],basis[j]; aa,bb=frac(a.exponent),frac(b.exponent)
        A=tuple(map(frac,a.center)); B=tuple(map(frac,b.center))
        linear=tuple(aa*x+bb*y for x,y in zip(A,B)); key=(aa+bb,linear)
        P=[float(v/(aa+bb)) for v in linear]
        # pref in Taylor (shifted-z) representation, independent of Hermite degrees.
        distance=np.asarray(a.center)-np.asarray(b.center)
        norm=a.norm*b.norm*np.exp(-float(aa*bb/(aa+bb))*(distance@distance))
        poly=np.polynomial.polynomial.polymul(
            np.polynomial.polynomial.polypow([P[2]-a.center[2],1],a.z_power),
            np.polynomial.polynomial.polypow([P[2]-b.center[2],1],b.z_power))
        relative.setdefault(key,[]).append((i,j))
        for k,val in enumerate(poly):
            mat=keys.setdefault((key,k),np.zeros((n,n)));mat[i,j]=mat[j,i]=norm*val
    generators=[]
    for m in keys.values():
        if np.linalg.norm(m)>0: generators.append(transform@m@transform/np.linalg.norm(m))
    ncoeff=sum(np.linalg.matrix_rank(np.stack([keys[k].reshape(-1)/np.linalg.norm(keys[k])
        for k in keys if k[0]==expkey and np.linalg.norm(keys[k])>0])) for expkey in relative)
    return generators,ncoeff


def invariant_ops(generators, basis):
    """Reynolds projection onto D2d invariants. Orthonormal traceless local matrices."""
    n=len(basis); mats=[]
    from itertools import permutations
    for perm in permutations(range(4)):
        if perm[0]//2!=perm[1]//2:continue
        m=np.zeros((n,n)); sign=-1 if perm[0]>=2 else 1
        for i in range(4):
            m[perm[i],i]=1; m[4+perm[i],4+i]=sign
        mats.append(m)
    av=[]; eye=np.eye(n)
    for a in generators:
        b=sum(m@a@m.T for m in mats)/len(mats); b-=np.trace(b)*eye/n
        av.append(b.ravel())
    _,s,v=np.linalg.svd(av,full_matrices=False)
    rank=sum(s>1e-12*s[0]); return v[:rank].reshape(-1,n,n), s[:rank]


def fixed_density_inversion(basis, data, case):
    """Convex dual over local potentials, full 36-dimensional singlet at each step.
    Each dual energy is a variational lower bound; numerical identity of densities
    is checked, including all non-invariant directions, on returning the ground state.
    """
    from scipy.optimize import root
    x=case['x8']; b,h,v=case['models'][-1]; dim=len(x)
    generators,rank=point_density_space(basis,x); ops,sv=invariant_ops(generators,basis)
    ops2=np.array([b.T@(np.kron(q,np.eye(dim))+np.kron(np.eye(dim),q))@b for q in ops]);
    _,states=eigh(h+v,subset_by_index=(0,0)); psi=states[:,0]; Gamma=(b@psi).reshape(dim,dim); gamma=2*Gamma@Gamma.T
    target=np.einsum('ij,aij->a',gamma,ops); tp=float(psi@h@psi); vp=float(psi@v@psi)
    ho=h-np.trace(h)/len(h)*np.eye(len(h)) # improve the eigensolver's norm scale
    energy_offset=float(np.trace(h)/len(h)); result=[]; w=np.zeros(len(ops))
    for lam in [1.,.875,.75,.625,.5,.375,.25,.125]:
        def evaluate(w):
            operator=ho+lam*v+np.tensordot(w,ops2,axes=1)
            e,q=eigh(operator);g=q[:,0]; val=e[0]+energy_offset-w@target
            og=ops2@g; grad=og@g-target; gap=e[1:]-e[0];trans=og@q[:,1:]
            jac=-2*(trans/gap)@trans.T
            return val,grad,jac,q,gap
        if rank==dim*(dim+1)//2:
            # The complete local matrix span contains h. At coupling lambda, adding
            # (lambda-1)h makes the supporting Hamiltonian exactly lambda*(h+v).
            w=(lam-1)*np.einsum('ij,aij->a',case['h8'],ops)
        else:
            fit=root(lambda z:evaluate(z)[1:3],w, jac=True,tol=2e-12); w=fit.x
            if np.max(np.abs(evaluate(w)[1]))>2e-8:
                # A trust-region least-squares density inversion, using the exact Hessian.
                from scipy.optimize import least_squares
                fit=least_squares(lambda z:evaluate(z)[1],w,jac=lambda z:evaluate(z)[2],
                                  ftol=1e-15,xtol=1e-15,gtol=1e-15,max_nfev=500)
                w=fit.x
        energy,grad,jac,q,gaps=evaluate(w); g=q[:,0];G=(b@g).reshape(dim,dim); difference=2*G@G.T-gamma
        residual=max(abs(np.sum(m*difference)) / np.linalg.norm(m) for m in generators)
        primal=float(g@(h+lam*v)@g); support_upper=tp+lam*vp
        result.append(dict(lam=lam,dual=energy,primal=primal,trial_upper=support_upper,
                            normalized_density_coefficient_error=residual,dual_primal_gap=primal-energy,
                            lower_upper_width=support_upper-energy,supported_gap=float(gaps[0]),
                            min_response_eig=float(np.linalg.eigvalsh(-jac)[0]),potential_norm=float(np.linalg.norm(w))))
    result.reverse()
    return dict(rank_density_products=int(rank),real_symmetric_one_body_dimension=36,
                rank_symmetric_traceless_potentials=len(ops),target_lam=1.,rows=result)


def result_case(alpha,beta,height,depth):
    R=1.;basis=make_basis(R,height,alpha,beta); data=integrals(basis)
    case=scan_curves(data,depth,target=.4); assert case is not None
    inv=fixed_density_inversion(basis,data,case);t=case['t']
    exact_density=np.array([row['dual'] for row in inv['rows'][:5]]); d3=np.diff(exact_density,n=3)/t
    raw=case['d3']/t; correction=exact_density-case['energies'][-1]
    s,k,u,w,g=data; model=case['models'][-1]
    bas,hm,vm=model; _,vec=eigh(hm+vm,subset_by_index=(0,0)); ground=vec[:,0]
    # L虏(R鲁) density mismatch at the unconstrained FCI points via Gaussian moments.
    # using Gaussian product coefficients allows exact polynomial integration instead of a mesh.
    # In AO coordinates both indices of an orthonormal-basis 1RDM transform with X.
    amplitude=(bas@ground).reshape(8,8);target=2*case['x8']@amplitude@amplitude.T@case['x8']
    def l2_distance(delta):
        d2=0.
        pairs=list(combinations_with_replacement(range(8),2))
        for p,(i,j) in enumerate(pairs):
            a,b=basis[i],basis[j]; z=delta[i,j]*(1 if i==j else 2)
            for q in range(p+1):
                l,m=pairs[q]; c,d=basis[l],basis[m]; zz=delta[l,m]*(1 if l==m else 2)
                orbs=(a,b,c,d); widths=np.array([f.exponent for f in orbs]); centers=np.array([f.center for f in orbs])
                prec=widths.sum(); P=widths@centers/prec
                pref=np.prod([f.norm for f in orbs])*(np.pi/prec)**1.5*np.exp(-np.sum(widths[:,None]*(centers-P)**2))
                pol=[1.]
                for orb in orbs:
                    if orb.z_power: pol=np.polynomial.polynomial.polymul(pol,[P[2]-orb.center[2],1.])
                d2+=(1 if q==p else 2)*z*zz*pref*np.dot(pol,moments(len(pol)-1,0,prec))
        return float(np.sqrt(max(0,d2))/case['scaling']**1.5)
    density_error=[]
    for state in case['states'][-1]:
        A=(bas@state).reshape(8,8); dm=2*case['x8']@A@A.T@case['x8'];density_error.append(l2_distance(dm-target))
    potential_checks=[]
    # Locate four minima of the actual smooth external potential, starting at the AO centers.
    from scipy.optimize import minimize
    centers=np.array([b.center for b in basis[:4]]);L=case['scaling'];B=case['height']
    def pot(u):
        return (-depth*np.sum(np.exp(-2*alpha*np.sum((u-centers)**2,axis=1)))+B*np.exp(-8*u[2]**2/height**2))/L**2
    for center in centers:
        fit=minimize(pot,center,method='BFGS',options={'gtol':1e-8});potential_checks.append([*list(fit.x*L),float(pot(fit.x))])
    # Variational estimates, computed in IEEE double precision: no claim of
    # interval-arithmetic enclosure in the rank-deficient case.
    row=inv['rows'][:5]; co=np.array([-1.,3.,-3.,1.]); bounds=[]
    for j in (0,1):
        lo=np.array([r['dual'] for r in row[j:j+4]]); up=np.array([r['trial_upper'] for r in row[j:j+4]])
        bounds.append([np.sum(co*np.where(co>0,lo,up))/t,np.sum(co*np.where(co>0,up,lo))/t])
    if inv['rank_density_products'] == 36:
        bounds = [[0.,0.],[0.,0.]]  # established by the linear-independence proof
    assert max(r['normalized_density_coefficient_error'] for r in inv['rows']) < 1e-7
    assert abs(g[0,0,0,0] - 2*np.sqrt(alpha/np.pi)) < 1e-12
    assert abs(k[0,0]-1.5*alpha)<1e-11 and abs(k[4,4]-2.5*beta)<1e-10
    assert np.max(np.abs(np.diag(s)-1))<1e-12
    assert np.max(np.abs(case['x8']@s@case['x8']-np.eye(8)))<1e-12
    assert min(np.linalg.eigvalsh(case['models'][-1][-1])) > 0
    return dict(alpha=alpha,beta=beta,R=R,h=height,depth=depth,plane_height=B,length_scale=L,
                variational_cell_bounds_over_t=bounds,
                potential_minima_xyz_energy=potential_checks,tI=t,tX_over_tI=float(case['hs'][0,2]/case['hs'][0,1]),
                site_coulomb_entries=[float(case['q'][0,0,j,j]) for j in (0,1,2)],
                s_max_non_density_integral_over_t=float(np.max(np.abs(case['q']-case['hdiag']))/t),
                cell_start=[.125,.25],cell_width=.125,cells_over_t=dict(density_only_s=raw[0].tolist(),
                all_eri_s=raw[1].tolist(),all_eri_sp_external=raw[2].tolist(),all_eri_sp_point_density=d3.tolist()),
                change_per_cell_over_t=dict(exchange_and_other_offdiagonal=(raw[1]-raw[0]).tolist(),
                orbital_polarization=(raw[2]-raw[1]).tolist(),density_repair=(d3-raw[2]).tolist()),
                unrestricted_density_L2_change=density_error,repair_energy_per_point_over_t=(correction/t).tolist(),
                fixed_density_inversion=inv)


def main():
    cases=[result_case(3,21,1.2,48),result_case(4,4,.9,72)]
    path=Path(__file__).resolve().parents[1]/'results'/'four_well_fci.json'
    path.write_text(json.dumps(cases,indent=2)+'\n',encoding='utf-8')
    for c in cases:
        print(c['alpha'],c['beta'],c['cells_over_t'],max(r['normalized_density_coefficient_error'] for r in c['fixed_density_inversion']['rows']))

if __name__=='__main__':
    main()
