"""Independent exact certificate on all 16 ordered configurations of a singlet."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json


VECTORS = [(198697, 368986, 10000000), (156072, 468167, 10000000),
           (506344, 2327570, 10000000), (1623066, 10000000, 279358),
           (1310538, 10000000, 115919)]
BOUNDS = [(-1, 0), (499, 500), (999, 1000), (1418, 1419), (1809, 1810)]
SITES = range(4)
PAIRS = list(product(SITES, repeat=2))
COORDS = [(Q(1, 6), 0, 0), (-Q(1, 6), 0, 0), (0, Q(1, 6), Q(1, 12)),
          (0, -Q(1, 6), Q(1, 12))]


def orbit(i, j):
    if i == j:
        return 0
    return 1 if i // 2 == j // 2 else 2


def hopping(i, j):
    return (0, -Q(1, 4), -Q(1, 1024))[orbit(i, j)]


def repulsion(i, j):
    return (9, 3, 4)[orbit(i, j)]


def verify():
    for i, j in PAIRS:
        if i != j:
            dsq = sum((a-b)**2 for a,b in zip(COORDS[i],COORDS[j]))
            assert dsq * repulsion(i,j)**2 == 1
    # Diagonalization by four explicit orthogonal eigenvectors.
    modes = [([1,1,1,1],20), ([1,1,-1,-1],4), ([1,-1,0,0],6), ([0,0,1,-1],6)]
    for mode, eig in modes:
        assert all(sum(repulsion(i,j)*mode[j] for j in SITES) == eig*mode[i] for i in SITES)
    rows = []
    for k, (dix, (lo,hi)) in enumerate(zip(VECTORS,BOUNDS), start=1):
        coupling = Q(k,8)
        f = {pair: dix[orbit(*pair)] for pair in PAIRS}
        assert all(f[i,j] == f[j,i] and f[i,j] > 0 for i,j in PAIRS)
        norm2 = sum(a*a for a in f.values())
        assert all(2*sum(f[i,j]**2 for j in SITES)*2 == norm2 for i in SITES)
        def apply(i,j):
            return (coupling*repulsion(i,j)*f[i,j] +
                    sum(hopping(i,b)*f[b,j] + hopping(j,b)*f[i,b] for b in SITES))
        quot = [apply(i,j)/f[i,j] for i,j in PAIRS]
        rayleigh = sum(f[i,j]*apply(i,j) for i,j in PAIRS)/norm2
        assert Q(lo,1000) < min(quot) <= rayleigh <= max(quot) < Q(hi,1000)
        rows.append(dict(coupling=str(coupling), amplitudes=dix, lo=str(Q(lo,1000)),
                         hi=str(Q(hi,1000)), minquot=str(min(quot)), maxquot=str(max(quot)),
                         rayleigh=str(rayleigh), density=['1/2']*4))
    upper = Q(BOUNDS[3][1]-3*BOUNDS[2][0]+3*BOUNDS[1][1]-BOUNDS[0][0],1000)
    lower = Q(BOUNDS[4][0]-3*BOUNDS[3][1]+3*BOUNDS[2][0]-BOUNDS[1][1],1000)
    assert upper == Q(-77,1000) and lower == Q(49,1000)
    return dict(rows=rows, negative_upper=str(upper), positive_lower=str(lower))


if __name__ == '__main__':
    result=verify()
    destination=Path(__file__).resolve().parents[1]/'results'/'four_site_exact.json'
    destination.write_text(json.dumps(result, indent=2)+'\n',encoding='utf-8')
    print(f"Exact third-difference bounds: < {result['negative_upper']} and > {result['positive_lower']}")
