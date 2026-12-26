"""Exact finite-language certificate for four equal inelastic particles."""
import json,sys
from pathlib import Path
from fractions import Fraction as F
from flint import fmpz_poly as Poly

CUTS=list(map(F,['.191659','.20','.22','.24','.32','.50','1']))
WIDTH=[20,28,15,13,10,9]
SHORT={'00','11','22','020','202','01010','10101','12121','21212'}
PERIOD='0121'
def need(test):
    if not test:raise ValueError('invalid or insufficient certificate')

def offsets(w,p,q):
    rows=[[Poly([int(i==j)]) for j in range(3)] for i in range(3)]
    out=[]
    for s in w:
        k=int(s)
        out.append(rows[k])
        following=[]
        for j in range(3):
            a=-2*p if j==k else 2*q
            b=p+q if abs(k-j)==1 else 0
            following.append([a*x+b*y for x,y in zip(rows[j],rows[k])])
        rows=following
    return out

def det(x,y,z):
    return sum(x[i]*(y[i-2]*z[i-1]-y[i-1]*z[i-2]) for i in range(3))

def row_test(w,i,j,p,q):
    need(type(i) is int and type(j) is int and 0<i<j<len(w)-1)
    ix=[0,i,j,len(w)-1]
    X=offsets(w,p,q)
    polys=[]
    for m in range(4):
        y=det(*(X[ix[k]] for k in range(4) if k!=m))
        polys.append(y*(-1)**m)
    # Every coefficient has the same weak sign. One nonzero constant term
    # gives strict support at all finite parameters including the left end.
    need(any(y[0] for y in polys))
    s=next(1 if y[0]>0 else -1 for y in polys if y[0])
    need(all(s*v>=0 for y in polys for v in y.coeffs()))
    # At the right end each row is replaced by its full-degree coefficient.
    need(any(y[sum(ix)-ix[m]] for m,y in enumerate(polys)))

def language(forbidden,L):
    words={''}
    for _ in range(L):
        words={w+i for w in words for i in '012' if (w+i)[1:] in words and w+i not in forbidden}
    return words

def peel(words):
    steps=0
    while True:
        A={w[:-1] for w in words};B={w[1:] for w in words}
        survivors={w for w in words if w[:-1] in B and w[1:] in A}
        if survivors==words:return words,steps
        words=survivors
        steps+=1

def block(k,cert,verbose=False):
    a,b=CUTS[k:k+2]
    p=Poly([a.numerator*b.denominator,b.numerator*a.denominator])
    q=Poly([a.denominator*b.denominator]*2)
    L=WIDTH[k];forbidden=SHORT.copy()
    need(type(cert) is list)
    for rec in cert:
        need(type(rec) is list and len(rec)==3)
        w,i,j=rec
        need(type(w) is str and 5<len(w)<=L and set(w)==set('012') and w not in forbidden)
        row_test(w,i,j,p,q)
        forbidden.update([w,w.translate(str.maketrans('02','20'))])
    words=language(forbidden,L)
    core,steps=peel(words)
    target={(PERIOD*(L+1))[i:i+L] for i in range(4)} if k==0 else set()
    need(core==target)
    if verbose:print('block',k,'length',L,'records',len(cert),'words',len(words),'passes',steps,'core',len(core))
    return words,steps

def verify(data,verbose=False):
    need(type(data) is list and len(data)==6)
    for k,c in enumerate(data):block(k,c,verbose)
    return True

if __name__=='__main__':
    verify(json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'words.json').read_text()),True)
