from pathlib import Path
OUT = Path(__file__).resolve().parent
import numpy as np, seaborn as sns, matplotlib.pyplot as plt
sns.set_theme(style="whitegrid",font="Microsoft YaHei",rc={"axes.unicode_minus":False})
fig,axs=plt.subplots(1,2,figsize=(12,6))
fig.subplots_adjust(left=.075,right=.97,bottom=.14,top=.78,wspace=.26)
ink='#20374d'; blue='#007e88'; red='#c55426'
fig.text(.064,.91,'奈奎斯特曲线   /   正频率支',fontsize=21,color=ink,weight='bold')
fig.text(.61,.91,r'$L(s)=250\,/\,[s(s+5)(s+15)]$',fontsize=17,color=ink)
def z(w):
 s=1j*w
 return 250/(s*(s+5)*(s+15))
w=np.geomspace(.1,1e5,5000)
for i,a in enumerate(axs):
 a.set_title(['01    低频端沿虚部负方向无限延伸','02    高频端从第二象限趋近原点'][i],loc='left',pad=15,color=ink)
 a.set(xlim=[(-1.1,.15),(-.19,.03)][i],ylim=[(-3.5,.55),(-.065,.095)][i],xlabel='Re',ylabel='Im')
 a.grid(color='#eaf0f3')
 for f in (a.axhline,a.axvline):f(0,color=ink,lw=1)
 sns.lineplot(x=z(w).real,y=z(w).imag,sort=False,estimator=None,ax=a,color=blue,lw=3)
 for v,u in ([(1.1,1.26),(3,3.5)],[(10,11),(18,21),(35,45)])[i]:
  a.annotate('',(z(u).real,z(u).imag),(z(v).real,z(v).imag),arrowprops=dict(arrowstyle='-|>',color=blue,mutation_scale=19,lw=2,shrinkA=0,shrinkB=0))
 sns.despine(ax=a,left=True,bottom=True)
a,b=axs
a.axvline(-8/9,ls='--',color=red,lw=1.6)
a.text(-.85,.24,r'$\mathrm{Re}=-8/9$',color=red)
a.text(-.69,-3.23,r'$\omega\to0^+,\quad \mathrm{Im}\to-\infty$',color=red,fontsize=14)
a.text(-.5,-1.6,'箭头表示频率增大',color=blue)
b.scatter([-1/6,0],[0,0],s=58,c=[red,'white'],edgecolors=[red,blue],zorder=5)
b.text(-.181,-.019,r'$(-1/6,\,0)$',color=red)
b.text(-.181,-.033,r'$\omega=5\sqrt{3}$',color=red)
b.annotate(r'$\omega\to\infty$',(-.001,.001),(-.066,-.033),color=blue,fontsize=15,arrowprops=dict(arrowstyle='->',color=blue))
b.text(-.168,.069,r'$\arg L\to -270^\circ$',color=blue,fontsize=15)
fig.savefig(OUT / 'nyquist250.png',dpi=180)
fig.savefig(OUT / 'nyquist250.pdf')
from PIL import Image
Image.open('nyquist250.png').resize((720,360)).save('nyq-check.png')
