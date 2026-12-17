"""CPU controls for the complex action, inversion and bond conventions."""
import sys
import json
import numpy as np
import cpu


def dense(op):
    x = np.eye(op.dim,dtype=complex if op.complex else float)
    y = np.empty_like(x)
    for a,b in zip(x,y):
        op.matvec(a,b)
    return y.T


def check_bonds(solve):
    lat = solve.lattice('r8',.5,-.3)
    p,orb = cpu.orbital_inversion(lat)
    inv = np.eye(24)[p]*orb[:,None]
    t = lat.one_body((0.,0.))
    b = cpu.bonds(lat)
    err = []
    for left,right in [('E','W'),('N','S'),('EN','WS')]:
        err.append(np.max(abs(inv@b[left]@inv-b[right])))
    for name in ['EW','NS']:
        err.append(np.max(abs(inv@b[name]@inv+b[name])))
    angle = np.zeros_like(t)
    for x,y in lat.cells:
        d = lat.idx(0,(x,y))
        e,n = lat.idx(1,(x,y)),lat.idx(2,(x,y))
        w,s = lat.idx(1,(x-1,y)),lat.idx(2,(x,y-1))
        for a,c,sign in [(e,n,1),(w,s,-1)]:
            for i,j in [(d,a),(a,c),(c,d)]:
                angle[i,j] += sign/3
                angle[j,i] -= sign/3
    j = -1j*t*angle
    err.append(np.max(abs(inv@j@inv+j)))
    err.append(np.max(abs(cpu.lattice(.5,.01).one_body((0.,0.))-(t-.01*j))))
    # Nonzero even and odd parts of a single east bond.
    norms = [np.linalg.norm((b['E']+p*b['W'])/2) for p in [1,-1]]
    print(json.dumps(dict(inversion_and_source_error=max(err),east_part_norms=norms)))
    assert max(err)<1.e-12 and min(norms)>1.


def embedding(s):
    v = np.zeros((576,s.dim),complex)
    for g in range(8):
        idx = (s.uimg[g,s.rep_u,None]*24+s.dimg[g,None,:]).ravel()
        v[idx,np.arange(s.dim)] = s.phase[g]/np.sqrt(8)
    return v


def matrix_check(solve,k,h):
    op = cpu.Operator(.5,k,h,pop=(1,1))
    lat = op.s.lat
    t = lat.one_body((0.,0.))+np.diag(lat.eps)
    a = np.kron(t,np.eye(24))+np.kron(np.eye(24),t)+np.diag(solve.potentials(lat).ravel())
    u = embedding(op.s)
    b = dense(op)
    action = np.max(abs(a@u-u@b))
    assert action<1.e-10, (k,h,action)
    print(json.dumps(dict(k=k,h=h,embedding_error=action)),flush=True)
    if op.complex:
        return
    p,orb = cpu.orbital_inversion(lat)
    i = np.eye(24)[p]*orb[:,None]
    inv = np.kron(i,i)
    projected = u.conj().T@inv@u
    direct = u.conj().T@a@u
    z = np.empty_like(b)
    for col,e in zip(z,np.eye(op.dim)):
        cpu.invert(e,col,*cpu.inverse_tables(op.s))
    err = np.max(abs(z.T-projected))
    assert err<1.e-12 and np.max(abs(z@z-np.eye(len(z))))<1.e-12
    vals,eig = np.linalg.eigh(projected)
    for parity in [-1,1]:
        v = eig[:,abs(vals-parity)<1.e-12]
        target = np.linalg.eigvalsh(v.conj().T@direct@v)[0]
        sub = cpu.Operator(.5,k,parity=parity,pop=(1,1))
        r = cpu.lanczos(sub,1.e-11,400,98017,None)
        diff = abs(r['energy']-target)
        assert diff<1.e-9 and r['residual']<1.e-11
        print(json.dumps(dict(k=k,eta=parity,rank=v.shape[1],inversion_error=err,
                              energy_error=diff,residual=r['residual'])),flush=True)


def action(solve,k,h):
    op = cpu.Operator(.5,k,h,pop=(3,2))
    s = op.s
    rng = np.random.default_rng(54)
    x = rng.standard_normal(s.dim)
    if op.complex:
        x = x+1j*rng.standard_normal(s.dim)
    y = np.empty_like(x)
    op.matvec(x,y)
    ref = s.matvec(x.astype(complex),np.empty(s.dim,complex))
    onsite = (s.ueps[s.rep_u,None]+s.deps[None,:]).ravel()
    ref += (solve.diagonal(s)-onsite)*x
    err = np.max(abs(ref-y))
    assert err<1.e-10
    row = dict(k=k,h=h,dim=s.dim,action_error=err)
    if not op.complex:
        tab = cpu.inverse_tables(s)
        ix,iy,z = (np.empty_like(x) for _ in range(3))
        cpu.invert(x,ix,*tab)
        cpu.invert(ix,z,*tab)
        assert np.array_equal(x,z)
        op.matvec(ix,z)
        cpu.invert(y,iy,*tab)
        row['commutator_error'] = np.max(abs(iy-z))
        assert row['commutator_error']<1.e-10
    print(json.dumps(row),flush=True)


if __name__=='__main__':
    cpu.load(sys.argv[1])
    check_bonds(cpu.solve)
    for k,h in [('G',0.),('X',0.),('M',0.),('N',0.),('N',.01),('X',.01),('M',.01)]:
        matrix_check(cpu.solve,k,h)
        action(cpu.solve,k,h)
