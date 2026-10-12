from pathlib import Path
import numpy as np, seaborn as sns, matplotlib.pyplot as plt
from PIL import Image
sns.set_theme(style="whitegrid",font="Microsoft YaHei")
w=np.unique(np.r_[0,np.geomspace(.0001,1e6,9000),np.sqrt(3),np.sqrt(5)])
s=1j*w
for i,(z,marks) in enumerate([(3*(s+2)/(s-1)**2,[.18,.63,1.5,3.9]),(2*(1-s)/(1+s)**2,[.16,.57,1.17,2.7])],1):
 z[-1]=0
 fig,ax=plt.subplots(figsize=(8,5))
 ax.axhline(0,color='#697783',lw=1)
 ax.axvline(0,color='#697783',lw=1)
 for a,d,c in [(z,1,'#006e88'),(z.conj(),-1,'#8350ab')]:
  sns.lineplot(x=a.real,y=a.imag,sort=False,estimator=None,ax=ax,color=c,lw=2.2)
  for m in marks:
   k=w.searchsorted(m)
   ax.annotate('',(a[k+d*24].real,a[k+d*24].imag),(a[k-d*24].real,a[k-d*24].imag),arrowprops=dict(arrowstyle='-|>',color=c,mutation_scale=18,lw=2))
 ax.scatter([-1],[0],color='#d33c30',marker='x',s=100,lw=2.5,zorder=6)
 ax.set_title(f'练习 {i}    /    完整 Nyquist 曲线',loc='left')
 ax.set(xlabel='Re',ylabel='Im')
 ax.grid(alpha=.3)
 ax.margins(.08,.1)
 fig.tight_layout()
 p=Path(__file__).with_name(f'q{i}.png')
 fig.savefig(p,dpi=150)
 im=Image.open(p);im.thumbnail((420,270));im.save(p.with_name(f'preview{i}.png'))

