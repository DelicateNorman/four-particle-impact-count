"""Discriminant identity and rigorous intervals for the constants."""
import sympy as s
from flint import arb as R,ctx
ctx.prec=256
x,r=s.symbols('x r')
a=(1+r)/2
D0=s.Matrix([[-r,0,0],[a,1,0],[0,0,1]])
D1=s.Matrix([[1,a,0],[0,-r,0],[0,a,1]])
F=(D1*D0)[::-1,:]
f=x**3-(1-r)**2*x*(1+x)/4+r*r
def sextic(t):
    return 17*(t**6+1)-138*(t**5+t)+831*(t**4+t**2)-3148*t**3
assert s.expand(F.charpoly(x).as_expr()-f)==0
assert s.expand(s.discriminant(f,x)-sextic(r)*(1+r)**2/256)==0
t=r+1/r
assert s.expand(r**3*(17*t**3-138*t**2+780*t-2872)-sextic(r))==0
assert 276**2<4*51*780 and 17*8-138*4+780*2-2872<0
lo=R('.191659');hi=R('.191660')
assert sextic(lo)>0 and sextic(hi)<0
for _ in range(140):
    mid=(lo+hi)/2
    if sextic(mid)>0:lo=mid
    else:
        assert sextic(mid)<0
        hi=mid
star=lo.union(hi)
d=(1-star)**2/4
lam=(d+(d*d+3*d).sqrt())/3
eta=2*lam-d
fr=(1-star)*(lam**2+lam)/2+2*star
k=2*fr/(lam**2*(6*lam-2*d))
beta=-lam.log()
nu=(k/beta**2-R(1)/4).sqrt()
C=2*(1-(-R.pi()/nu).exp())/beta
assert eta>lam>0 and star+R(1)/144<R('.2')
assert 2*lam>((1+star)/2)**2 and lam+star>((1+star)/2)**2
assert nu>0 and R('1.20507')<C<R('1.20508')
for label,value in [('r*',star),('lambda',lam),('eta',eta),('kappa',k),
                    ('constant-law divergence',2*R.pi()/k.sqrt()),('nu',nu),('candidate C',C)]:
    print(label,value.str(23))
