"""Exact Gaussian product dependence at bond midpoints: a ten-orbital FCI test.
Run from any directory. 1RDM and local-potential algebra use the full Gaussian density.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from itertools import permutations
from pathlib import Path
import json
from scipy.linalg import eigh
from scipy.optimize import least_squares,root
import four_well_fci as fw


def group_generators(basis, generators):
    n=len(basis); actions=[]
    for p in permutations(range(4)):
        if p[0]//2!=p[1]//2:continue
        u=np.zeros((n,n)); sign=(-1 if p[0]>=2 else 1)
        for i in range(4):
            u[p[i],i]=1
            if n==10:u[4+p[i],4+i]=sign
        u[n-2+p[0]//2,n-2]=1;u[n-2+p[2]//2,n-1]=1
        actions.append(u)
    a=[]
    for g in generators:
        x=sum(u@g@u.T for u in actions)/len(actions);x-=np.trace(x)/n*np.eye(n);a.append(x.ravel())
    _,s,v=np.linalg.svd(a,full_matrices=False);return v[:sum(s>s[0]*1e-12)].reshape(-1,n,n)


def setup(alpha,beta,vertical,depth,target=.4,p_shell=True,ratio=.004):
    # Orbitals represent the same potential as the eight-orbital calculations. Add
    # only the two normalized s Gaussians at (A+ + A-)/2 and (B+ + B-)/2.
    sites=fw.make_basis(1.,vertical,alpha,beta); anchors=sites if p_shell else sites[:4]
    basis=anchors+[fw.Orbital((0.,0.,z),alpha,0) for z in (-vertical/2,vertical/2)]
    data=fw.integrals(basis);s,k,w,wall,g=data
    # Use the four s orbitals as a reference for the same wall and length scaling.
    seed=fw.scan_curves(data,depth,ratio,target);
    if seed is None:return None
    x=fw.lowdin(s);L=seed['scaling'];h=x@(k-depth*w+seed['height']*wall)@x/L**2
    g=fw.orth_eri(g,x)/L;b,one,two=fw.hamiltonians(h,g)
    gens,rank=fw.point_density_space(basis,x); ops=group_generators(basis,gens)
    n=len(basis);eye=np.eye(n);op2=np.array([b.T@(np.kron(eye,m)+np.kron(m,eye))@b for m in ops]);
    return dict(alpha=alpha,beta=beta,h=vertical,D=depth,L=L,wall=seed['height'],t=seed['t'],basis=basis,
                b=b,one=one,two=two,ops=ops,op2=op2,gens=gens,rank=int(rank),seed_cells=(seed['d3'][0]/seed['t']).tolist())


def computation(d, target_lam=1., dense=False):
    b,one,two,ops,op2=(d[k] for k in ('b','one','two','ops','op2'));n=len(d['basis']);eye=np.eye(len(one));t=d['t']
    # Subtract the large identity once before diagonalization; differences are in t units.
    offset=one.trace()/len(one); one=one-offset*eye;one=one/t; two=two/t
    generators=np.stack([g.ravel() for g in d['gens']]); _,sing,vh=np.linalg.svd(generators,full_matrices=False)
    density_basis=vh[:d['rank']]
    e,q=eigh(one+target_lam*two);g0=q[:,0];ps=(b@g0).reshape(n,n); dm0=2*ps@ps.T
    target=op2@g0@g0; tp=g0@one@g0;vp=g0@two@g0;w=np.zeros(len(ops)); rows=[]
    if dense: grid=np.unique(np.r_[np.linspace(.125,1,57),target_lam]); order=sorted(grid,key=lambda l:abs(l-target_lam))
    else: grid=np.unique(np.r_[np.arange(1,9)/8,target_lam]);order=sorted(grid,key=lambda l:abs(l-target_lam))
    solutions={};
    for l in order:
        if solutions:w=solutions[min(solutions,key=lambda a:abs(l-a))].copy()
        def esolve(vs):
            energy,v=eigh(one+l*two+np.tensordot(vs,op2,axes=1));psi=v[:,0];gs=op2@psi;trans=gs@v[:,1:];gap=energy[1:]-energy[0];
            grad=gs@psi-target; jac=-2*(trans/np.maximum(gap,1e-14))@trans.T
            return energy[0]-target@vs,grad,jac,psi,gap[0]
        if l!=target_lam:
            fit=root(lambda z:esolve(z)[1:3],w,jac=True,tol=1e-12,options=dict(maxfev=120))
            w=fit.x
            if max(abs(esolve(w)[1]))>1e-7:
                fit=least_squares(lambda z:esolve(z)[1],w,jac=lambda z:esolve(z)[2],
                    gtol=1e-14,ftol=1e-14,xtol=1e-14,max_nfev=400,x_scale='jac');w=fit.x
        e,res,j,psi,gap=esolve(w);ps=(b@psi).reshape(n,n);delta=2*ps@ps.T-dm0
        err=max(abs(np.sum(m*delta))/np.linalg.norm(m) for m in d['gens']);upper=tp+l*vp
        # Reconstruct an exactly feasible real singlet in exact arithmetic.
        # Remove only the local-density-visible component of the 1RDM error;
        # take a signed square root, choosing each sign by alignment to psi.
        corrected=dm0+(delta.reshape(-1)-density_basis.T@(density_basis@delta.ravel())).reshape(n,n)
        occ, natural=eigh((corrected+corrected.T)/2); repaired_err=None; repair_val=None
        if occ[0]>0:
            signs=np.where(np.diag(natural.T@ps@natural)>=0,1.,-1.); recovered=(natural*(signs*np.sqrt(occ/2)))@natural.T
            feasible=b.T@recovered.ravel(); repair_val=float(feasible@(one+l*two)@feasible)
            repaired_err=max(abs(np.sum(m*(2*recovered@recovered.T-dm0)))/np.linalg.norm(m) for m in d['gens'])
            upper=min(upper,repair_val)
        solutions[l]=w
        rows.append(dict(lam=float(l),dual=float(e),endpoint_upper=float(tp+l*vp),trial_upper=float(upper),repaired_upper=repair_val,repaired_density_error=repaired_err,corrected_occupation_min=float(occ[0]),width=float(upper-e),density_error=float(err),gap=float(gap),free_energy=float(eigh(one+l*two,eigvals_only=True)[0])))
    rows.sort(key=lambda r:r['lam']); cent=[next(r for r in rows if abs(r['lam']-k/8)<1e-12) for k in range(1,9)];
    fd=np.diff([r['dual'] for r in cent],n=3); free=np.diff([r['free_energy'] for r in cent],n=3); wid=np.array([r['width'] for r in cent]);
    bounds=[(v-wid[i]-3*wid[i+2],v+3*wid[i+1]+wid[i+3]) for i,v in enumerate(fd)]
    free_s_levels=fw.scan_curves(fw.integrals(d['basis'][:4]),d['D'])
    # The four-site electronic Hamiltonians identical to the wall/length-calibration
    # model are compared at the entire grid, including the later positive cell.
    baseline=[]
    for _,hs,vs in free_s_levels['models'][:2]:
        baseline.append(np.diff([eigh(hs+k*vs/8,eigvals_only=True)[0] for k in range(1,9)],n=3)/t)
    parent_basis=fw.make_basis(1.,d['h'],d['alpha'],d['beta']); parent_integrals=fw.integrals(parent_basis)
    parent=fw.scan_curves(parent_integrals,d['D']); _,hs,vs=parent['models'][-1]
    assert abs(parent['t']/t-1)<1e-12
    bare_sp=np.diff([eigh(hs+k*vs/8,eigvals_only=True)[0] for k in range(1,9)],n=3)/t
    return dict(comparison_cells_over_t=dict(s_diagonal=baseline[0].tolist(),s_all_eri=baseline[1].tolist(),
            sp_no_midpoints_all_eri_free=bare_sp.tolist(),
            sp_no_midpoints_fixed_own_endpoint_density_exact=[0.]*5,
            augmented_all_eri_free=free.tolist(),augmented_fixed_point_density=fd.tolist(),
            intrawell_p_change=(bare_sp-baseline[1]).tolist(),midpoint_addition_to_sp=(free-bare_sp).tolist()
               if n==10 else None,
            exchange_and_other_offdiagonal=(baseline[1]-baseline[0]).tolist(),
            augmented_basis_induced=(free-baseline[1]).tolist(),density_repair=(fd-free).tolist()),
                model={k:d[k] for k in ('alpha','beta','h','D','L','wall','rank','t','seed_cells')},
                orbital_count=n, density_rank=d['rank'],diag_count=len(w),target_lam=target_lam,
                units='energies divided by |tI|, minus a common one-body constant',rows=rows,
                dual_cells=fd.tolist(),free_cells=free.tolist(),bounds=bounds,
                maximum_residual=max(r['density_error'] for r in rows))

def main():
    cases=[]
    for beta,polarization,lref in [(16.,True,1.),(24.,True,.375),(24.,False,1.)]:
        model=setup(2.,beta,.9,8.,p_shell=polarization)
        run=computation(model,lref)
        assert run['maximum_residual']<1e-9
        assert all(row['corrected_occupation_min']>0 for row in run['rows'])
        assert all(row['repaired_density_error']<1e-10 for row in run['rows'])
        assert max(run['dual_cells'])>1e-6 and min(run['dual_cells'])< -1e-6
        cases.append(run)
    path=Path(__file__).resolve().parents[1]/'results'/'ghost_bonds.json'
    path.write_text(json.dumps(cases,indent=2)+'\n',encoding='utf-8')
    for run in cases:
        print(run['orbital_count'],run['model']['beta'],run['target_lam'],run['dual_cells'])

if __name__=='__main__':
    main()
