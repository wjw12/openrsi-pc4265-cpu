"""Recover the odd Γ state by a second pass through the stored recurrence."""
import sys
from pathlib import Path
import json
import time

import numpy as np
import numba as nb
from scipy.linalg import eigh_tridiagonal

J = Path(__file__).resolve().parent.parent/'followup'
sys.path.insert(0,str(J))
import cpu


@nb.njit(cache=True,parallel=True)
def accumulate(psi,c,v):
    for i in nb.prange(len(psi)):
        psi[i] += c*v[i]


def recover(op):
    lines=(J/'gamma_half_odd.txt').read_text().splitlines()
    a,b=np.array([[float(t) for t in l.split()[1:3]] for l in lines[1:-1]]).T
    e,c = eigh_tridiagonal(a,b[:-1],select='i',select_range=(0,0))
    v = np.random.default_rng(97531).standard_normal(op.dim)
    op.project(v)
    cpu.solve.normalize(v,np.linalg.norm(v))
    prev,w = np.zeros_like(v),np.empty_like(v)
    psi = np.zeros_like(v)
    start = time.perf_counter()
    for j in range(len(a)):
        accumulate(psi,c[j,0],v)
        if j%20==0:
            print('step',j,round(time.perf_counter()-start,2),flush=True)
        if j+1==len(a):
            break
        op.matvec(v,w)
        cpu.solve.step(v,w,prev,a[j],b[j-1] if j else 0.)
        prev,v,w = v,w,prev
        cpu.solve.normalize(v,b[j])
    norm = float(np.linalg.norm(psi))
    psi /= norm
    cpu.invert(psi,w,*op.tables)
    odd = float(np.linalg.norm(psi+w))
    cpu.solve.apply(psi,w,*op.args)
    energy = float(np.dot(psi,w))
    residual = float(np.linalg.norm(w-energy*psi))
    print(json.dumps(dict(steps=len(a),norm=norm,odd_error=odd,energy=energy,
                          residual=residual,estimate=abs(b[-1]*c[-1,0]),
                          seconds=round(time.perf_counter()-start,2))),flush=True)
    assert abs(norm-1)<1.e-5 and odd<1.e-10 and abs(energy+15.250688095198711)<2.e-6
    assert residual<2.e-6
    return psi


if __name__=='__main__':
    cpu.load(sys.argv[1])
    op = cpu.Operator(.5,'G',parity=-1)
    np.save(sys.argv[2],recover(op))
