"""Rational free-flight witness at r=1/5. Coordinates are shifted for the rod diameter."""
from fractions import Fraction as F
target='012101210121012101210102101'

def trajectory(initial,closing,r):
    # Reconstruct absolute particle positions and velocities.
    x=[F(0)];v=[F(0)]
    for g,q in zip(initial,closing):
        x.append(x[-1]+g)
        v.append(v[-1]-q)
    center=sum(v)/4
    v=[w-center for w in v]
    word=''
    times=[]
    while True:
        pairs=[((x[i+1]-x[i])/(v[i]-v[i+1]),i) for i in range(3) if v[i]>v[i+1]]
        if not pairs:return word,times
        dt,i=min(pairs)
        assert dt>0 and len(times)<100
        times.append(dt+sum(times[-1:]))
        x=[y+dt*z for y,z in zip(x,v)]
        assert x[i]==x[i+1] and all(x[j]<x[j+1] for j in range(3) if j!=i)
        g=v[i]-v[i+1]
        v[i]-=(1+r)*g/2
        v[i+1]+=(1+r)*g/2
        assert v[i+1]-v[i]==r*g and sum(v)==0
        word+=str(i)

def example():
    q=[F(5,6625932),F(6014119,8584294),F(1)]
    gaps=[u+w for u,w in zip(q,[F(0),F(2763403,3944361),F(1)])]
    return trajectory(gaps,q,F(1,5))
if __name__=='__main__':
    w,t=example()
    assert w==target and t[0]==1
    print('r=1/5 maximum witness',len(w),w)
    print('last time and shortest free flight',format(float(t[-1]),'.11g'),format(float(min(b-a for a,b in zip(t,t[1:]))),'.11g'))
