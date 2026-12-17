"""Independent nine-hole CPU replay using only the two pinned CPU modules."""
from pathlib import Path
import hashlib
import json
import sys

BASE = Path(sys.argv[1]).resolve()
for file,digest in [('solve.py','de3b374c07f06d8bfc33fcecbe67ae3f1ea88d673addc658cd3c183f6096ed42'),
                    ('ed3.py','e6a81b5c7a433186daa7c9a8f35b896a6faec2cfcb05fc74e97a6639585cff7a')]:
    assert hashlib.sha256((BASE/file).read_bytes()).hexdigest()==digest
sys.path.insert(0,str(BASE))
import solve
s = solve.ed3.Sector(solve.lattice('r8',.5,-.3),5,4,(0.,0.))
assert s.dim==56455938
print('sector G at Delta 0.5, seed 98017, dimension',s.dim,flush=True)
op = solve.RealSector(s)
r = solve.lanczos(op,1.e-6,600,98017,sys.stdout)
print(json.dumps(r),flush=True)
ref, = [z for z in map(json.loads,(BASE/'nine.jsonl').read_text().splitlines())
        if z['delta']==.5 and z['k']=='G' and z['field']==0]
assert r['residual']<1.e-6 and abs(r['energy']-ref['E'])<2.e-6
