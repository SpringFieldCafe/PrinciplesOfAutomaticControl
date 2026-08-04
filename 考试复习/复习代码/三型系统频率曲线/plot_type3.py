from pathlib import Path
OUT = Path(__file__).resolve().parent
import numpy as np, matplotlib.pyplot as p
p.rcParams['font.family']='Microsoft YaHei'
f,ax=p.subplots(1,2,figsize=(10,4.7))
def z(w):
 s=1j*w
 return 12/(s**3*(1+s)*(2+s))
for a,x,y,title in zip(ax,[(-1,11),(-.035,.155)],[(-3,17),(-.095,.055)],['低频段从右上方进入','放大原点附近']):
 a.set(xlim=x,ylim=y,title=title,xlabel='Re',ylabel='Im')
 a.axhline(0,color='gray',lw=.8);a.axvline(0,color='gray',lw=.8)
 w=np.geomspace(.1,100,5000);v=z(w)
 a.plot(v.real,v.imag,color='#007c87',lw=2)
 for t in [.61,.83,1.52,2.1,3]:
  u,b=z(t),z(t*1.04)
  a.annotate('',(b.real,b.imag),(u.real,u.imag),arrowprops=dict(arrowstyle='-|>',mutation_scale=16,color='#007c87'))
 a.scatter([1,0],[0,0],color='#cc5325')
ax[0].text(1.35,.4,r'$\omega=\sqrt{2}$')
ax[1].text(.005,.006,r'$\omega\to\infty$')
f.suptitle(r'$G(s)=12/[s^3(s+1)(s+2)]$    正频率奈奎斯特曲线')
f.tight_layout();f.savefig(OUT / 'type3.png',dpi=155)
