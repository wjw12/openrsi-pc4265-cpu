"""Remove a quarter-turn pair from the odd Γ block and minimize the complement."""
import json
import sys
import time
from pathlib import Path
import numba as nb
import numpy as np
from scipy.linalg import eigh_tridiagonal
from rebuild import cpu


def rotation(s):
    # Signed orbital permutation for a +π/2 turn. We apply its transpose.
    lat = s.lat
    p = np.array([lat.idx([0,2,1][a],(-y-int(a==2),x))
                  for a in range(3) for x,y in lat.cells])
    signs = np.repeat([1,1,-1],lat.Nc)
    R = np.eye(lat.n)[p]*signs[:,None]
    j,so = cpu.orbital_inversion(lat)
    assert np.array_equal(R@R,np.eye(lat.n)[j]*so[:,None])
    t = lat.one_body((0.,0.))+np.diag(lat.eps)
    v = cpu.solve.potentials(lat)
    assert np.max(abs(R@t@R.T-t))<1.e-12
    assert np.max(abs(abs(R)@v@abs(R.T)-v))<1.e-12
    b = cpu.bonds(lat)
    assert np.max(abs(R.T@b['E']@R-b['N']))<1.e-12
    assert np.all(s.k==0)

    def images(cfg,rank):
        idx,sgn = cpu.solve.ed3._images(cfg,p[None,:],rank)
        multiplier = np.ones(len(cfg),np.int8)
        for i in np.flatnonzero(signs<0):
            multiplier *= (1-2*((cfg>>i)&1)).astype(np.int8)
        return idx[0],sgn[0]*multiplier

    ui,us = images(s.ucfg,s.urank)
    di,ds = images(s.dcfg,s.drank)
    z = ui[s.rep_u]
    g = s.g0_of[z]
    row = s.rep_of[z]
    sign = us[s.rep_u]*s.usgn[g,z]
    col = np.ascontiguousarray(s.dimg[:,di])
    dsign = np.ascontiguousarray(s.dsgn[:,di]*ds)
    return row,g,sign,col,dsign


@nb.njit(parallel=True,cache=True,fastmath=True)
def coeff(v,a,b):
    c=d=0.
    for j in nb.prange(v.size):
        c+=v[j]*a[j]
        d+=v[j]*b[j]
    return c,d


@nb.njit(parallel=True,cache=True)
def remove(v,a,b,c,d):
    for j in nb.prange(v.size):
        v[j]-=c*a[j]+d*b[j]


def project(v,a,b):
    remove(v,a,b,*coeff(v,a,b))


def pair(op,a):
    tab = rotation(op.s)
    b,u,v,w = (np.empty_like(a) for _ in range(4))
    cpu.invert(a,b,*tab)
    cpu.invert(b,u,*tab)
    square = np.linalg.norm(u+a)
    overlap = abs(np.dot(a,b))
    assert square<1.e-10 and overlap<1.e-10
    assert max(abs(np.linalg.norm(z)-1) for z in [a,b])<1.e-10
    cpu.solve.apply(a,u,*op.args)
    cpu.solve.apply(b,v,*op.args)
    cpu.invert(u,w,*tab)
    comm = np.linalg.norm(w-v)
    assert comm<1.e-10
    e = np.dot(a,u)
    res = max(np.linalg.norm(a*e-u),np.linalg.norm(b*e-v))
    assert res<2.e-6 and abs(e+15.250688095198711)<2.e-6
    print(json.dumps(dict(E=e,residual=res,rotation_error=square,
                          orthogonality=overlap,commutator=comm)),flush=True)
    return b,e


def remaining(op,a,b,e,seed=36791,tol=1.e-5,limit=750):
    v = np.random.default_rng(seed).standard_normal(op.dim)
    op.project(v)
    project(v,a,b)
    startnorm=float(np.linalg.norm(v))
    assert startnorm<15000
    cpu.solve.normalize(v,startnorm)
    prev,w = np.zeros_like(v),np.empty_like(v)
    alpha,beta = [],[]
    start = time.perf_counter()
    leak = 0.
    for i in range(1,limit+1):
        leak = max(leak,*map(abs,coeff(v,a,b)))
        assert leak<1.e-10
        op.matvec(v,w)
        project(w,a,b)
        d = cpu.solve.dot(v,w)
        h = cpu.solve.step(v,w,prev,d,beta[-1] if beta else 0.)
        alpha.append(d)
        beta.append(h)
        val,c = eigh_tridiagonal(alpha,beta[:-1],select='i',select_range=(0,0))
        res = abs(h*c[-1,0])
        print(i,d,h,val[0],res,round(time.perf_counter()-start,3),flush=True)
        if res<tol:
            break
        prev,v,w = v,w,prev
        cpu.solve.normalize(v,h)
    endnorm=float(np.linalg.norm(w)/h)
    assert endnorm<1.00001
    result = dict(seed=seed,E=val[0],residual=res,iterations=i,leakage=leak,
                  startnorm=startnorm,endnorm=endnorm,
                  separation=val[0]-e,seconds=round(time.perf_counter()-start,2))
    print(json.dumps(result),flush=True)
    assert res<tol and val[0]-e>1.e-4


if __name__=='__main__':
    cpu.load(sys.argv[1])
    op = cpu.Operator(.5,'G',parity=-1)
    a=np.load(sys.argv[2])
    b,e=pair(op,a)
    remaining(op,a,b,e)
