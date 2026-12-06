"""Conservative exact bounds for the analytic continuum proof. All comparisons use
fractions. No numerical quadrature is needed to certify the signs. The estimates
for the function-space terms are derived in CERTIFICATE.md and GAP.md.
"""
from fractions import Fraction as Q
from pathlib import Path
import json


def main():
    r = Q(1, 10**8)
    eps = r**3
    eta = 3*r*r                          # eta <= 2(1+2r) eps/Z, Z>=r
    # R>=r/eps and C0<1. Hence 2 sqrt(C0/R)<=2r.
    dirichlet_ratio = (1+2*r)**2/(1-2*r)
    kinetic = Q(22,7)**2/8 * dirichlet_ratio # pi < 22/7
    mx_deficit = 3*r                     # X=1/sqrt3; maximal distance <=sqrt3(1+3r)
    m_deficit = 2*r                      # diameter <=2(1+3r)
    x_excess = 3*r + 4*eta               # peak pairs + residual cross tube events
    bridge_potential = 14*eps/r**2       # split a ball of radius r about observation point
    sep_excess = 2*r + 4*bridge_potential
    qcap = 8*r                          # M-m >=1/(8r), D-m<=1
    assert qcap < Q(3,10000)**2
    penalty = 4*r+5*Q(3,10000)           # 2sqrt(eta)+5sqrt(qcap)
    assert Q(4,7)**2*3 < 1              # X-I>1/14
    slope_time = 42                     # lambda/K <= 3/(X-I) < 42
    lower_loss = max(slope_time*mx_deficit,penalty+slope_time*m_deficit)
    upper_loss = slope_time*max(x_excess,sep_excess)
    assert kinetic < Q(5,4) and lower_loss < Q(1,100) and upper_loss < Q(1,100)
    error=Q(1,100); c=Q(5,4)
    neg=c-Q(3,2)+8*error; pos=4-3*c-8*error
    assert neg==-Q(17,100) and pos==Q(17,100)
    data={name:str(value) for name,value in dict(r=r,eps=eps,eta_upper=eta,
           directional_form_ratio_upper=dirichlet_ratio,sep_kinetic_over_K_upper=kinetic,
           double_occupancy_upper_under_threshold=qcap,variance_penalty_upper=penalty,
           bridge_potential_sup_upper=bridge_potential,sep_coulomb_excess_upper=sep_excess,
           lower_envelope_error_upper=lower_loss,upper_envelope_error_upper=upper_loss,
           short_cell_over_K_upper=neg,long_cell_over_K_lower=pos).items()}
    dest=Path(__file__).resolve().parents[1]/'results'/'rational_certificate.json'
    dest.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print('sep kinetic/K <=',float(kinetic),'envelope error <=',float(max(lower_loss,upper_loss)),
          'certified cells/K <=',neg,'and >=',pos)

if __name__=='__main__':
    main()
