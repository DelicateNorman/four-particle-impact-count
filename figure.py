"""Physical timings from a rational trajectory and the signed slow oscillation."""
import numpy as np
from flight import example
import matplotlib.pyplot as plt
ink='#17354F';teal='#047A6A';red='#AF4224'
plt.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#B8C6D0','xtick.color':ink,'ytick.color':ink})
w,t=example()
dt=[float(b-a) for a,b in zip(t,t[1:])]
k=np.arange(2,len(w)+1)
fig,(a,b)=plt.subplots(1,2,figsize=(10.8,3.6))
fig.subplots_adjust(left=.08,right=.975,bottom=.21,top=.84,wspace=.36)
a.plot(k,dt,color='#C0C9D0',lw=1.3)
for j,col in zip('012',[ink,teal,red]):
    ids=[i for i in k if w[i-1]==j]
    a.scatter(ids,[dt[i-2] for i in ids],s=30,color=col,label='Type '+j,zorder=4)
a.set(yscale='log',xlabel='Impact number',ylabel='Time from previous impact',xlim=(1.2,28),ylim=(2e-14,2.),xticks=[2,7,12,17,22,27])
a.set_title('A    Exact 27-impact example',loc='left',weight='bold',pad=12)
a.legend(frameon=False,fontsize=8,loc='upper right',handletextpad=.3)
r=.192
d=(1-r)**2/4
root=next(v for v in np.roots([1,-d,-d,r*r]) if v.imag>0)
theta=np.angle(root)
j=np.arange(0,69)
v=np.sin((j+.5)*theta)
b.plot(j,v,color=teal,lw=2.4)
b.axhline(0,lw=.9,color=ink)
b.scatter(j[v<=0],v[v<=0],s=18,color=red,zorder=3)
b.set(xlabel='Reflected block number  j',ylabel=r'Scaled outer speed  $x_j/\rho^j$',
      ylim=(-.62,1.1),xlim=(-1,69))
b.set_title('B    Slow mode at r = 0.192',loc='left',weight='bold',pad=12)
b.text(3,-.38,'Positive through block '+str(j[v>0][-1]),fontsize=10,color=teal)
fig.savefig('counts.png',dpi=210)
