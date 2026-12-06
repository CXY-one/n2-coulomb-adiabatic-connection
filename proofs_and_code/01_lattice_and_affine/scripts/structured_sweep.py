"""Explore the symmetry-preserving four-site family; independent floating-point ED.
Eigenvectors of the 3x3 block are in the normalized orbit-sum basis (4,4,8).
F'''/6 is the centered-resolvent expectation; grid values are diagnostics.
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigh
OUT = Path(__file__).resolve().parents[1] / 'results'


def compute(onsite, partner, other, bridge, couplings):
    v = np.array([onsite, partner, other], dtype=float)
    hop = -np.sqrt(8.) * bridge
    k = np.array([[0., -.5, hop], [-.5, 0., hop], [hop, hop, -.5]])
    rows = []
    for l in couplings:
        e,q = eigh(k+l*np.diag(v)); g = q[:,0]; excited = q[:,1:]
        w = g @ (v*g)
        response = excited @ ((excited.T @ (v*g)) / (e[1:]-e[0]))
        rows.append((e[0], w, 6*np.sum((v-w)*response**2)))
    return np.array(rows)


def main():
    grid = np.arange(9)/8
    groups = []
    for d in (7,9,11,13):
        for i in (2,3,4):
            for x in (3,4,5):
                if min(d-i,d+i-2*x) <= 0:  # retain only positive definite site kernels
                    continue
                for t in (1/1024,1/128,1/32,1/8,1/4):
                    a = compute(d,i,x,t,grid)
                    diffs = np.diff(a[:,0],n=3)
                    groups.append(dict(U=[d,i,x],bridge=t, min_cell=float(diffs.min()),
                                       max_cell=float(diffs.max()),weak_a3=float(a[0,2]/6)))
    rows = compute(9,3,4,1/1024,np.arange(257)/256)
    examples = [(r/256,float(rows[r,2])) for r in (0,80,96,100,102,104,112,128,256)]
    data = dict(tested=len(groups),mixed=sum(g['min_cell'] < -1e-9 and g['max_cell']>1e-9 for g in groups),
                example_W_second=examples, examples=groups)
    (OUT/'structured_sweep.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print('structured fixed-density families:',data['tested'],'opposite cell signs:',data['mixed'])
    print('W second derivative at selected couplings:',examples)

if __name__ == '__main__':
    main()
