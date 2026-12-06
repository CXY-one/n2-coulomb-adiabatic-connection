"""Exact crossing and finite-difference scales in the large-on-site limit.
Run from any directory with `python scripts/deep_well_limit.py`.
Energies are after subtracting the common linear term U_X * lambda.
"""
from pathlib import Path
import json
import sympy as s
import numpy as np
from scipy.linalg import eigh

lam, hop, d, i, x = s.symbols('lam t D I X',real=True)
opposite = lam*x-2*hop
same = lam*(d+i)/2 - s.sqrt(lam**2*(d-i)**2/4+4*hop**2)
# At a crossing the squared equation has this polynomial; the positive
# solution obeys the original square-root sign when D+I>2X, D>X>I, t>0.
residual = s.factor((lam*((d+i)/2-x)+2*hop)**2-(lam**2*(d-i)**2/4+4*hop**2))
assert s.expand(residual-lam*(2*hop*(d+i-2*x)-lam*(x-i)*(d-x)))==0
crossing = 2*hop*(d+i-2*x)/((x-i)*(d-x))
limit = s.limit(crossing,d,s.oo)
assert s.simplify(limit-2*hop/(x-i))==0
# On positive couplings the limiting constrained energy after subtraction
# is min(-2t, -(X-I)lambda). Choose Delta=X-I so lambda*=1/2 at t=1/4.
t0 = s.Rational(1,4); delta = 1
points = [s.Rational(k,8) for k in range(1,7)]
energies = [min(-2*t0,-delta*l) for l in points]
thirds = [energies[k+3]-3*energies[k+2]+3*energies[k+1]-energies[k] for k in range(3)]
assert thirds==[0,-t0/2,t0/2]
# Finite-D for t_X=0 and positive lambda: |error| <= 4t²/(lambda(D-I)).
# ‖T_X^(1)+T_X^(2)‖≤4|t_X|; min eigenvalue and Levy search inherit the bound.
rows=[]
for D in (9,32,128,512,2048):
 es=[]
 for l in points:
  bridge=1/1024; l=float(l); k=-np.sqrt(8)*bridge
  compressed=np.array([[l*D,-.5,k],[-.5,l*3,k],[k,k,l*4-.5]])
  es.append(float(eigh(compressed,eigvals_only=True)[0]-4*l))
 rows.append({'D':D,'third_differences':np.diff(es,n=3).tolist()})
estimate=8*(4*t0**2/(s.Rational(1,4)*(256-3))+4*s.Rational(1,1024))
assert estimate<t0/2
report=dict(crossing=str(crossing),positive_root_limit=str(limit),points=list(map(str,points)),
            limiting_cells=list(map(str,thirds)),uniform_cell_error_D_ge_256=str(estimate),finite_rows=rows)
(Path(__file__).resolve().parents[1]/'results'/'deep_well_limit.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print('large-D zero-bridge cells:',thirds,'absolute finite-D and bridge error <=',estimate)
