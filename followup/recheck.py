"""Standard-library audit of a short stored Lanczos tridiagonal."""
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import sys


def lowest(a,b):
    # Sylvester's criterion applied to T-xI. Bisection is independent of LAPACK.
    with localcontext() as ctx:
        ctx.prec=110
        radius = max(abs(x) for x in a)+2*max(abs(x) for x in b)+1
        lo,hi = -radius,radius
        bsq = [x*x for x in b]
        for _ in range(280):
            x = (hi+lo)/2
            p,q = D(0),D(1)
            for i,d in enumerate(a):
                p,q = q,(d-x)*q-(bsq[i-1]*p if i else 0)
                if q<=0:
                    hi=x
                    break
            else:
                lo=x
        x = (hi+lo)/2
        # The last beta is unused in T. Recover v by recurrence from v[0]=1.
        prev,v,total = D(0),D(1),D(1)
        for i in range(len(a)-1):
            prev,v = v,((x-a[i])*v-(b[i-1]*prev if i else 0))/b[i]
            total += v*v
        return x,abs(b[-1]*v)/total.sqrt()


def audit(path):
    lines=path.read_text().splitlines()
    r=json.loads(lines[-1])
    data=[s.split() for s in lines[1:-1]]
    assert all(len(t)==6 and int(t[0])==i+1 for i,t in enumerate(data))
    assert len(data)==r['iterations']
    a,b,e,res = ([D(z[j]) for z in data] for j in range(1,5))
    assert all(x>0 for x in b)
    for n in sorted({n for n in [1,5,20,50,100,len(data)] if n<=len(data)}):
        v,t=lowest(a[:n],b[:n])
        assert abs(v-e[n-1])<D('1e-10') and abs(t-res[n-1])<D('1e-10')
        print(n,format(v,'.15f'),format(t,'.12E'))
    assert abs(float(v)-r['energy'])<1.e-10 and abs(float(t)-r['residual'])<1.e-10
    if path.name=='gamma_half.txt':
        assert abs(v-D('-15.250688095198711'))<D('2e-6') and t<D('1e-6')
    elif path.name=='gamma_half_odd.txt':
        assert abs(v-D('-15.25068809519891'))<D('2e-6') and t<D('1e-6')
    print('Tridiagonal arithmetic passed. No spectral completeness certificate.')


if __name__=='__main__':
    paths = [Path(s) for s in sys.argv[1:]] if len(sys.argv)>1 else [
        Path(__file__).with_name(name) for name in ('gamma_half.txt','gamma_half_odd.txt')]
    for path in paths:
        print(path.name)
        audit(path)
