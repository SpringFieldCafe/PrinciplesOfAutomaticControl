from pathlib import Path
OUT = Path(__file__).resolve().parent
import numpy as np, matplotlib.pyplot as p
import seaborn as sns
sns.set_theme(style='white',font='Microsoft YaHei')
p.rcParams.update({'font.family':'Microsoft YaHei','font.size':13,'text.color':'#183249'})
f,axs=p.subplots(1,2,figsize=(12,6))
f.subplots_adjust(top=.78,bottom=.12,wspace=.12,left=.03,right=.97)
r='#df531f';b='#007783';g='#8798aa';c=-8/9
f.text(.05,.91,'Ⅰ 型系统的补笔',fontsize=21,weight='bold')
f.text(.48,.91,r'$L(s)=250/[s(s+5)(s+15)]$',fontsize=18)
def L(s):return 250/(s*(s+5)*(s+15))
def arrow(x,y,u,v,col):
 a.annotate('',(u,v),(x,y),arrowprops=dict(arrowstyle='-|>',color=col,lw=2.5,mutation_scale=20,shrinkA=0,shrinkB=0))
for i,a in enumerate(axs):
 R=[5,150][i]
 e=10/3/R
 z=L(e*np.exp(1j*np.linspace(-np.pi/2,np.pi/2,5000)))
 w=L(1j*np.geomspace(e,1000,5000))
 a.axis('off');a.set_aspect('equal')
 a.axvline(c,color=g,ls='--')
 sns.lineplot(ax=a,x=z.real,y=z.imag,sort=False,estimator=None,color=r,lw=3)
 sns.lineplot(ax=a,x=w.real,y=w.imag,sort=False,estimator=None,color=b,lw=3)
 a.scatter(z[-1].real,z[-1].imag,color=r,s=60,zorder=5)
 if not i:
  a.set(xlim=(-5.7,6.3),ylim=(-6,6))
  a.set_title('①  顺时针补右半圆（缩小示意）')
  a.axhline(0,color=g,lw=.9,zorder=0);a.axvline(0,color=g,lw=.9,zorder=0)
  a.text(5.2,.25,'Re');a.text(.15,5.45,'Im')
  a.scatter(z[0].real,z[0].imag,color=r)
  a.text(-1.2,4.8,'起点',ha='right',color=r);a.text(-1.2,-5,'终点',ha='right',color=r)
  for j in [600,2500,4600]:
   h,k=z[j-110],z[j+110];arrow(h.real,h.imag,k.real,k.imag,r)
  arrow(-.825,-3.5,-.78,-2.6,b)
  a.text(-1.15,1.7,r'$x=-8/9$',ha='right')
  a.text(1,1.55,'补笔 180°',color=r)
  a.text(-1.25,-1.6,'正频率支',color=b,ha='right')
 else:
  a.set(xlim=(-2.4,2.4),ylim=(-150.9,-147))
  a.set_title('②  放大下端，看箭头怎么接')
  arrow(1.6,-149.98,.65,-149.991,r);arrow(c,-149.2,c,-148.45,b)
  a.text(.25,-149.71,'补笔向左',color=r)
  a.text(-.71,-148.4,'沿正频率支向上',color=b)
  a.text(-.71,-148.73,r'$\omega: 0^+\rightarrow+\infty$',color=b)
  a.text(c,-150.34,r'$x\approx-8/9$',ha='center')
  a.text(-1.08,-147.4,'渐近线',ha='right',color=g)
f.text(.5,.04,'橙色为补笔，青色为正频率支。右图取更大的半径，只显示下端附近。',ha='center')
f.savefig(OUT / 'nyquist_arrows.png',dpi=180)
f.savefig(OUT / 'nyquist_arrows.pdf')

