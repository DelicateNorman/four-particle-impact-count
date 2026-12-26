"""Independent integer interpolation at consecutive parameter samples and word DFS."""
import json,math
from pathlib import Path
from functools import lru_cache
P=Path(__file__).resolve().parent
a=[191659,200000,220000,240000,320000,500000,1000000]
W=[20,28,15,13,10,9]
words=json.loads((P/'words.json').read_text())

@lru_cache(None)
def basis(m):
 # Columns are factorial(m) times binomial(t,j).
 out=[[math.factorial(m)]]
 for j in range(1,m+1):
    u=out[-1]
    out.append([(p-(j-1)*q)//j for p,q in zip([0]+u,u+[0])])
 return out
def recover(y):
 z=[0]*len(y)
 for b in basis(len(y)-1):
    for j,c in enumerate(b):z[j]+=c*y[0]
    y=[c-b for b,c in zip(y,y[1:])]
 return z
def check(block,w,i,j):
 ix=(0,i,j,len(w)-1)
 steps=[int(c) for c in w]
 ys=[[]for u in ix]
 for x in range(sum(ix)+1):
    r=a[block]+a[block+1]*x
    c=10**6*(1+x)
    T=[]
    # Four particle velocity columns from three initial gap basis vectors.
    for l in range(3):
        v=[int(m<=l) for m in range(4)]
        z=[]
        for n,k in enumerate(steps):
            d=v[k]-v[k+1]
            if n in ix:z.append(d)
            v=[2*c*u for u in v]
            v[k]-=(c+r)*d
            v[k+1]+=(c+r)*d
        T.append(z)
    for m in range(4):
        p,q,r=([u[j] for j in range(4) if j!=m] for u in T)
        det=p[0]*(q[1]*r[2]-q[2]*r[1])+p[1]*(q[2]*r[0]-q[0]*r[2])+p[2]*(q[0]*r[1]-q[1]*r[0])
        ys[m].append(det*(-1)**m)
 pol=[recover(y) for y in ys]
 signs={1 if v>0 else -1 for y in pol for v in y if v}
 assert len(signs)==1
 assert any(y[0] for y in pol)
 assert any(y[sum(ix)-ix[j]] for j,y in enumerate(pol))
for k,block in enumerate(words):
 banned=set('00 11 22 020 202 01010 10101 12121 21212'.split())
 for w,i,j in block:
    check(k,w,i,j)
    banned.add(w)
    banned.add(''.join(str(2-int(ch)) for ch in w))
 def grow(w):
    if len(w)==W[k]:return {w}
    return set().union(*(grow(w+t)for t in '012' if all((w+t)[j:] not in banned for j in range(len(w)+1))))
 full=grow('')
 alive=full
 for t in range(len(alive)+1):
    new={w for w in alive if any(w[1:]+s in alive for s in '012') and any(s+w[:-1] in alive for s in '012')}
    if alive==new:break
    alive=new
 target={('0121'*8)[i:i+W[k]] for i in range(4)} if k==0 else set()
 assert alive==target
 print('block',k,'interpolated',len(block),'words',len(full),'passes',t,'core',len(alive),flush=True)
