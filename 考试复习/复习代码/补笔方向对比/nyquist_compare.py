from pathlib import Path
OUT = Path(__file__).resolve().parent
import seaborn as sns,numpy as np,matplotlib.pyplot as plt
sns.set_theme(style='white',font='Microsoft YaHei')
f,axs=plt.subplots(1,3,figsize=(14,5.6))
f.subplots_adjust(left=.025,right=.975,top=.81,bottom=.17,wspace=.12)
ink='#20374d';b='#007e88';r='#c55426';g='#687da0'
f.text(.04,.91,'同一道题的三张图',fontsize=19,weight='bold',color=ink)
f.text(.48,.91,r'$L(s)=250/[s(s+5)(s+15)]$',fontsize=16,color=ink)
def arrow(z,u,c):
 a.annotate('',(u.real,u.imag),(z.real,z.imag),arrowprops=dict(arrowstyle='-|>',color=c,mutation_scale=16,lw=1.7,shrinkA=0,shrinkB=0))
def line(z,c,d='-',pos=[]):
 sns.lineplot(x=z.real,y=z.imag,sort=False,estimator=None,ax=a,color=c,lw=2.2,ls=d)
 for p in pos:
  j=int(p*len(z));arrow(z[j-5],z[j+5],c)
def label(x,y,s,c=ink):a.text(x,y,s,color=c,fontsize=11,ha='center',va='center')
t=np.linspace(0,1,600)
for i,a in enumerate(axs):
 a.set(xlim=(-1.48,1.56),ylim=(-1.45,1.45),aspect='equal');a.axis('off')
 a.set_title(['①  s 平面  ·  绕开原点','②  视频  ·  从 C 逆时针补笔','③  课件  ·  完整围线方向'][i],color=ink,fontsize=14)
 arrow(-1.42,1.42,ink);arrow(-1.34j,1.34j,ink)
 label(1.42,-.12,'σ' if not i else 'Re');label(-.16,1.32,'jω' if not i else 'Im')
 if not i:
  for k in [-1,1]:line(1j*(k*.82+(t-.5)*.72),b,'-',[.5])
  line(.46*np.exp(1j*np.pi*(t-.5)),r,'--',[.27,.74])
  label(-.14,-.48,'A');label(.59,0.13,'B');label(-.14,.48,'C');label(-.63,.13,'原点极点');a.scatter(0,0,marker='x',color=ink)
 else:
  w=np.geomspace(.01,10000,600);s=1j*w;z=250/(s*(s+5)*(s+15))
  z=z.real+1j*np.where(z.imag<0,1.14*z.imag/(.30+abs(z.imag)),.42*np.tanh(z.imag*35))
  line(z,b,'-',[.37,.57]);label(-1.04,-1.25,'C  (0+)',b)
  a.scatter([-1,-1/6],[0,0],color=ink,s=20);label(-1.1,.13,'−1');label(-.43,.105,'−1/6')
  label(.19,.12,'O');label(1.26,.14,'B',r)
  if i==2:
   line(z.conjugate()[::-1],g,'--',[.46,.63]);label(-1.04,1.26,'A  (0-)',g)
  for k in ([-1] if i==1 else [1,-1]):
   line(-.889*(1-t)+1.14j*k,r,'--')
  line(1.14*np.exp(1j*np.pi*((t-1)/2 if i==1 else .5-t)),r,'--',[.5] if i==1 else [.25,.75])
 label(0,-1.43,['A → B → C   逆时针 180°','C → B   仅表示补笔顺序','A → B → C   顺时针 180°'][i],r)
f.text(.05,.04,'示意图   |   纵向压缩无穷远处，放大原点附近。青色为正频率，灰蓝色为负频率，橙色为绕极点对应的弧段。',color=ink)
for ext,dpi in [('png',170),('pdf',170),('small.png',78)]:f.savefig(OUT / ('nyquist_compare.'+ext),dpi=dpi)


