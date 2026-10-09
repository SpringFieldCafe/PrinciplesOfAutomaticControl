import matplotlib
matplotlib.use('Agg')
import seaborn as sns,numpy as np, matplotlib.pyplot as plt
from pathlib import Path
from PIL import Image
sns.set_theme(style='whitegrid')
fig,axes=plt.subplots(2,2,figsize=(11,8))
for i,(ax,f,marks) in enumerate(zip(axes.flat,[lambda s:(1+2*s)/(s*(s-1)),lambda s:-3*(2*s*s+s+1)/(s+1)**3,lambda s:((s*s+1)/(s+1)**2)**2-1,lambda s:(s*s+1)*(s-2)/(s+1)**3-1],[[.38,1,3],[.32,.75,1.45,4],[.18,.55,1.8,5],[.18,.54,1.5,4]]),3):
 w=np.unique(np.r_[np.geomspace(.16 if i==3 else .00001,1e6,6000),1])
 z=f(1j*w);z[-1]=0
 ax.axhline(0,color='gray',lw=1);ax.axvline(0,color='gray',lw=1)
 def draw(a,idx,c):
  sns.lineplot(x=a.real,y=a.imag,sort=False,estimator=None,ax=ax,color=c,lw=2)
  for k in idx:
   ax.annotate('',(a[k+15].real,a[k+15].imag),(a[k-15].real,a[k-15].imag),arrowprops=dict(arrowstyle='-|>',color=c,mutation_scale=15,lw=1.7))
 for d,c in [(1,'#006e88'),(-1,'#8350ab')]:draw(z if d==1 else z[::-1].conj(),[w.searchsorted(m) if d==1 else len(w)-1-w.searchsorted(m) for m in marks],c)
 if i==3:draw(f(.16*np.exp(1j*np.linspace(-np.pi/2,np.pi/2,1001))),[265,730],'#ce791e')
 ax.scatter([-1],[0],color='crimson',marker='x',s=75,lw=2,zorder=6)
 ax.set_title('Q'+str(i),loc='left',weight='bold')
 ax.grid(alpha=.35);ax.margins(.12)
fig.tight_layout()
p=Path(__file__).with_name('more.png');fig.savefig(p,dpi=170)
im=Image.open(p);im.thumbnail((720,550));im.save(p.with_name('more-preview.png'))

