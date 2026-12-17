"""Nine-hole replay with the NumPy/SciPy/Numba modules from accepted #1972."""
import argparse
from pathlib import Path
import sys, time, json, hashlib
import numpy as np
import numba as nb
from scipy.linalg import eigh_tridiagonal

K = dict(G=(0,0), X=(0,1), M=(1,1), N=(.5,.5), P=(.5,-.5), Q=(-.5,.5), Y=(1,0))
DIGESTS = dict(solve='de3b374c07f06d8bfc33fcecbe67ae3f1ea88d673addc658cd3c183f6096ed42',
               ed3='e6a81b5c7a433186daa7c9a8f35b896a6faec2cfcb05fc74e97a6639585cff7a')


def load(root):
    root = Path(root).resolve()
    for name,digest in DIGESTS.items():
        if hashlib.sha256((root/(name+'.py')).read_bytes()).hexdigest()!=digest:
            raise ValueError(f'{name}.py differs from pinned #1972')
    sys.path.insert(0,str(root))
    global solve
    import solve
    for mod in (solve,solve.ed3):
        assert Path(mod.__file__).resolve().parent==root


def bonds(lat):
    """Spin-independent bond operators in the ed3 orbital gauge."""
    t = lat.one_body((0.,0.))
    b = {name:np.zeros_like(t) for name in ('E','N','W','S','EN','WS','EW','NS')}
    for x,y in lat.cells:
        d = lat.idx(0,(x,y))
        sites = dict(E=lat.idx(1,(x,y)),W=lat.idx(1,(x-1,y)),
                     N=lat.idx(2,(x,y)),S=lat.idx(2,(x,y-1)))
        for name,op in b.items():
            i,j = (d,sites[name]) if len(name)==1 else (sites[name[0]],sites[name[1]])
            op[i,j] -= 1j*t[i,j]
            op[j,i] += 1j*t[j,i]
    return b


def lattice(delta,field):
    lat = solve.lattice('r8',delta,-.3)
    if field:
        b = bonds(lat)
        j = (b['E']+b['EN']-b['N']-b['W']-b['WS']+b['S'])/3
        original = lat.one_body
        lat.one_body = lambda a: original(a)-field*j
    return lat


def orbital_inversion(lat):
    p = np.array([lat.idx(a,(-x-int(a==1),-y-int(a==2)))
                  for a in range(3) for x,y in lat.cells])
    return p,np.repeat([1,-1,-1],lat.Nc)


def inverse_tables(s):
    """Factor inversion into a row map and one down-spin permutation per translation."""
    assert max(abs(s.phase.imag))<1.e-12
    p,orb = orbital_inversion(s.lat)
    def images(cfg,rank):
        idx,sgn = solve.ed3._images(cfg,p[None,:],rank)
        multiplier = np.ones(len(cfg),np.int8)
        for i in np.flatnonzero(orb<0):
            multiplier *= (1-2*((cfg>>i)&1)).astype(np.int8)
        return idx[0],sgn[0]*multiplier
    ui,us = images(s.ucfg,s.urank)
    di,ds = images(s.dcfg,s.drank)
    z = ui[s.rep_u]
    g = s.g0_of[z]
    row = s.rep_of[z]
    sign = us[s.rep_u]*s.usgn[g,z]*np.rint(s.phase[g].real).astype(np.int8)
    col = np.ascontiguousarray(s.dimg[:,di])
    dsign = np.ascontiguousarray(s.dsgn[:,di]*ds)
    return row,g,sign,col,dsign


@nb.njit(parallel=True,cache=True)
def invert(v,z,row,g,sign,col,dsign):
    nd = col.shape[1]
    for i in nb.prange(len(row)):
        for j in range(nd):
            z[i*nd+j] = (sign[i]*dsign[g[i],j])*v[row[i]*nd+col[g[i],j]]


@nb.njit(parallel=True,cache=True)
def merge(x,y,eta):
    for i in nb.prange(x.size):
        x[i] = .5*(x[i]+eta*y[i])


class Operator:
    def __init__(self,delta,k,field=0.,parity=0,pop=(5,4)):
        s = self.s = solve.ed3.Sector(lattice(delta,field),*pop,np.pi*np.asarray(K[k]))
        assert max(s.sp_of_rep)==-1
        self.dim = s.dim
        self.parity = parity
        self.complex = bool(field or max(abs(s.phase.imag))>1.e-12)
        if parity:
            assert not self.complex
            self.tables = inverse_tables(s)
            self.tmp = np.empty(s.dim)
        if self.complex:
            col = s.uh_col
            g = s.g0_of[col]
            up = np.conj(s.uh_amp*s.phase[g]*s.usgn[g,col])
            self.args = (solve.diagonal(s),s.uh_ptr,s.off[s.rep_of[col]],g,up,
                         s.dh_ptr,s.dh_col,s.dh_amp.conj(),s.dimg,s.dsgn)
        else:
            self.args = solve.RealSector(s).args

    def project(self,v):
        if self.parity:
            invert(v,self.tmp,*self.tables)
            merge(v,self.tmp,self.parity)

    def matvec(self,v,w):
        solve.apply(v,w,*self.args)
        self.project(w)


@nb.njit(cache=True,parallel=True)
def reduce_complex(v,w,prev,a,b):
    n2 = 0.
    for i in nb.prange(v.size):
        z = w[i]-a*v[i]-b*prev[i]
        w[i] = z
        n2 += z.real*z.real + z.imag*z.imag
    return np.sqrt(n2)


def lanczos(op,tol,limit,seed,log):
    rng = np.random.default_rng(seed)
    v = rng.standard_normal(op.dim)
    if op.complex:
        v = v+1j*rng.standard_normal(op.dim)
    op.project(v)
    solve.normalize(v,np.linalg.norm(v))
    prev,w = np.zeros_like(v),np.empty_like(v)
    alpha,beta = [],[]
    t = time.perf_counter()
    for i in range(1,limit+1):
        op.matvec(v,w)
        a = np.vdot(v,w)
        assert abs(a.imag)<1.e-10
        step = reduce_complex if op.complex else solve.step
        b = step(v,w,prev,a.real,beta[-1] if beta else 0.)
        alpha.append(a.real)
        beta.append(b)
        val,c = eigh_tridiagonal(alpha,beta[:-1],select='i',select_range=(0,0))
        res = abs(b*c[-1,0])
        if log is not None:
            print(i,a.real,b,val[0],res,round(time.perf_counter()-t,3),file=log,flush=True)
        if res<tol:
            break
        prev,v,w = v,w,prev
        solve.normalize(v,b)
    return dict(energy=val[0],residual=res,iterations=i)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('base',type=Path)
    ap.add_argument('series',choices=['nine','parity','field'])
    ap.add_argument('delta',type=float)
    ap.add_argument('k',choices=K)
    ap.add_argument('--h',type=float,default=0.)
    ap.add_argument('--eta',type=int,choices=[-1,0,1],default=0)
    ap.add_argument('--seed',type=int,default=98017)
    ap.add_argument('--steps',type=int,default=1200)
    args = ap.parse_args()
    load(args.base)
    rows = map(json.loads,(args.base/(args.series+'.jsonl')).read_text().splitlines())
    ref, = [r for r in rows if (r['delta'],r['k'],r.get('field',0.),r.get('parity',0))==
            (args.delta,args.k,args.h,args.eta)]
    op = Operator(args.delta,args.k,args.h,args.eta)
    assert op.dim==56455938
    print('sector',args.series,args.delta,args.k,args.h,args.eta,'seed',args.seed,
          'dimension',op.dim,flush=True)
    tol = 1.e-8 if args.series=='field' else 1.e-6
    result = lanczos(op,tol,args.steps,args.seed,sys.stdout)
    error = abs(result['energy']-ref['E'])
    print(json.dumps(dict(**result,reference=ref['E'],difference=error)),flush=True)
    if result['residual']>=tol or error>=2*tol:
        raise SystemExit('CPU convergence or energy gate unresolved')


if __name__=='__main__':
    main()
