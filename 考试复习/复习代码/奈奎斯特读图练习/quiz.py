from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
sns.set_theme(style="whitegrid",font="Microsoft YaHei")
w=np.r_[0,np.geomspace(.001,1e5,5000)]
s=1j*w
for i,(z,marks) in enumerate([(.85*(s-2)/(1+s)**2,[.23,.94,3.4]),(3/((s-1)*(s+2)),[.43,1.35,3])],1):
 fig,ax=plt.subplots(figsize=(7,4.9))
 ax.set_aspect('equal',adjustable='box')
 ax.axhline(0,color='#667788',lw=1)
 ax.axvline(0,color='#667788',lw=1)
 for a,d,c in [(z,1,'#006e88'),(z.conj(),-1,'#8350ab')]:
  sns.lineplot(x=a.real,y=a.imag,sort=False,estimator=None,ax=ax,color=c,lw=2.3)
  for m in marks:
   k=w.searchsorted(m)
   ax.annotate('',(a[k+d*19].real,a[k+d*19].imag),(a[k-d*19].real,a[k-d*19].imag),arrowprops=dict(arrowstyle='-|>',color=c,mutation_scale=18,lw=2))
 ax.scatter([-1],[0],color='#d33c30',marker='x',s=85,lw=2.6,zorder=6)
 ax.set_title(f'第 {i} 题     /     完整 Nyquist 曲线      P = {i-1}',loc='left',pad=14)
 ax.set(xlabel='Re',ylabel='Im')
 ax.grid(alpha=.32)
 ax.margins(.1,.12)
 fig.tight_layout()
 fig.savefig(Path(__file__).with_name(f'q{i}.png'),dpi=155,bbox_inches='tight')
