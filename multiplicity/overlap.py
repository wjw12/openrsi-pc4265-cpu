"""Upper bound on a hypothetical omitted eigenvector's starting overlap."""
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING
from pathlib import Path
import json
import sys


def inverse_bounds(rows,upper):
    # Bound the first column of (S T S - upper I)^(-1), S=diag(1,-1,...).
    # Convert logged round-trip decimals to the actual binary64 coefficients.
    a,b = zip(*[(D.from_float(float(line[1])),D.from_float(float(line[2]))) for line in rows])
    assert all(y>0 for y in b)
    with localcontext() as c:
        c.prec=65
        pivots=[]
        z=[D(1)]
        for i,h in enumerate(a):
            c.rounding=ROUND_CEILING
            sub = (b[i-1]*b[i-1]/pivots[-1]) if i else D(0)
            if i:
                z.append(z[-1]*b[i-1]/pivots[-1])
            c.rounding=ROUND_FLOOR
            pivot=h-upper-sub
            if pivot<=0:
                raise ValueError('Unresolved pivot at step '+str(i+1))
            pivots.append(pivot)
        c.rounding=ROUND_CEILING
        v=D(0)
        total=D(0)
        for i in reversed(range(len(z))):
            v=(z[i]+b[i]*v)/pivots[i]
            if i==len(z)-1:
                corner=v
            total+=v
        return b[-1]*corner,total


def evaluate(path,allow_prefix=False):
    lines=path.read_text().splitlines()
    pair=json.loads(lines[0])
    completed=lines[-1].startswith('{') and len(lines)>1
    if not completed and not allow_prefix:
        raise ValueError('Need completed run')
    if completed:
        info=json.loads(lines.pop())
        assert info['startnorm']<15000 and info['endnorm']<1.00001
        assert info['leakage']<1.e-10 and info['residual']<1.e-5
        assert info['separation']>1.e-4
    rows=[t.split() for t in lines[1:]]
    assert all(len(row)==6 and int(row[0])==i+1 for i,row in enumerate(rows))
    if completed:
        assert len(rows)==info['iterations']
    if completed:
        # A separate tridiagonal solve by the first addendum's Decimal bisection.
        sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'followup'))
        from recheck import lowest
        a,b=zip(*[(D.from_float(float(t[1])),D.from_float(float(t[2]))) for t in rows])
        energy,residual=lowest(a,b)
        assert abs(float(energy)-info['E'])<1.e-10
        assert abs(float(residual)-info['residual'])<1.e-10
        assert abs(info['E']-pair['E']-info['separation'])<1.e-12
        print('independent energy',format(energy,'.15f'),'residual',format(residual,'.11E'))
    upper=D('-15.250688095198711')+D('0.0001')
    corner,total=inverse_bounds(rows,upper)
    print('steps',len(rows),'threshold',upper,'complete',completed)
    print('terminal multiplier upper',corner,'row sum upper',total)
    with localcontext() as ctx:
        ctx.prec=50
        ctx.rounding=ROUND_CEILING
        for err in ('0','1e-10','1e-8','1e-6'):
            estimate=corner*D('1.00001')+total*D(err)
            # Assume |<q,g> - startnorm * <q,v1>| <= 10^-8.
            gaussian=D(15000)*estimate+D('1e-8')
            # 2/pi < 0.637. Requires TWO fixed orthogonal hidden directions.
            p=min(D(1),D('.637')*gaussian**2)
            print('defect',err,'start overlap <=',estimate,
                  'two-direction Gaussian event bound',p)
    return pair


if __name__=='__main__':
    evaluate(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('complement.txt'),
             '--prefix' in sys.argv)
