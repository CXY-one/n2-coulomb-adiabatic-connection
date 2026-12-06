"""Exact Taylor jet of the four-site singlet block, and the three-site control."""
from pathlib import Path
import json
import sympy as s
l, e, q = s.symbols('l e q', real=True)
t = s.Rational(1,1024)
# Amplitudes per configuration (not normalized orbit vectors). The matrix is
# self-adjoint with weights 4,4,8. The all-ones vector is the PF vector at zero.
h = s.Matrix([[9*l,-s.Rational(1,2),-4*t],[-s.Rational(1,2),3*l,-4*t],
              [-2*t,-2*t,4*l-s.Rational(1,2)]])
p = h.charpoly(e).as_expr(); es = next(v for v in p.free_symbols if v.name=='e')
root = -s.Rational(1,2)-4*t
jet = root; coeff = []
for k in (1,2,3):
    term = s.expand(p.subs(es,jet+q*l**k)).coeff(l,k)
    c, = s.solve(term,q); coeff.append(c); jet += c*l**k
assert coeff[2] > 0
# For the equilateral trimer the uniform diagonal/off-diagonal orbit vectors
# have sizes 3 and 6. Each diagonal configuration has four hopping neighbours.
triangle_block = s.Matrix([[0, -2*s.sqrt(2)],[-2*s.sqrt(2),l-2]])
triangle = (l-2-s.sqrt((l-2)**2+32))/2
assert s.simplify((triangle_block - triangle*s.eye(2)).det()) == 0
third = 48*(l-2)/((l-2)**2+32)**s.Rational(5,2)
assert s.simplify(s.diff(triangle,l,3)-third)==0
assert s.simplify(third.subs(l,0)/6) == -s.Rational(1,486)
report={'four_site_E0':str(root),'four_site_a1_a2_a3':list(map(str,coeff)),
        'triangle_a3':'-1/486','triangle_third':str(third)}
(Path(__file__).resolve().parents[1]/'results'/'exact_jets.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(report)
