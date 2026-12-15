from pathlib import Path
import numpy as np
import matplotlib.pyplot as p
p.rcParams['font.sans-serif']=['Microsoft YaHei']
p.rcParams['axes.unicode_minus']=False
w=np.geomspace(1,50,1500)
T=150/(150-w*w+5j*w)
f,(a,b)=p.subplots(2,1,figsize=(8,5),sharex=True,layout='constrained')
a.plot(w,20*np.log10(abs(T)))
b.plot(w,np.angle(T,deg=True))
for ax,x,y,label,c in [(a,11.726,7.966,'谐振峰 7.97 dB，频率 11.73','darkorange'),(a,18.466,-3.01,'带宽 18.47','teal'),(b,12.247,-90,'自然频率 12.25','purple')]:
 ax.axhline(y,ls=':',color=c)
 ax.axvline(x,ls='--',color=c)
 ax.scatter(x,y,color=c)
 ax.text(1.1,y+(.6 if ax==a else 6),label,color=c)
for ax in (a,b):
 ax.set_xscale('log')
 ax.set_xlim(1,50)
 ax.grid(alpha=.15,which='both')
a.axhline(0,color='gray',lw=.8)
a.set_ylim(-24,13)
a.set_ylabel('闭环幅值 (dB)')
b.set_ylabel('闭环相位 (°)')
b.set_xlabel('角频率 (rad/s)')
b.set_xticks([1,2,5,10,15,20,30,50],labels='1 2 5 10 15 20 30 50'.split())
f.savefig(Path(__file__).with_suffix('.png'),dpi=150)
