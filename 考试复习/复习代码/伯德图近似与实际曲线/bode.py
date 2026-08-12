from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams.update({'font.sans-serif':['Microsoft YaHei'],'font.size':12})
w=np.logspace(-1,3,2000)
def db(x):
    s=1j*np.asarray(x)
    return 20*np.log10(abs(10*(1+.5*s)/(s*(1+.1*s)*(1+.01*s))))
x=np.array([.1,2,10,100,1000])
y=20*np.log10(5)+np.array([20*np.log10(20),0,0,-20,-60])
fig,ax=plt.subplots(figsize=(10,6))
ax.set_xscale('log')
ax.set(xlim=(.1,1000),ylim=(-50,46),ylabel='幅值 L (dB)',xlabel='角频率 ω (rad/s)   ·   对数刻度')
ax.set_xticks([.1,1,2,10,100,1000],['0.1','1','2','10','100','1000'])
ax.grid(which='both',alpha=.17)
ax.axhline(0,color='gray',lw=1)
for a in x[1:-1]: ax.axvline(a,color='#778899',ls=':')
ax.plot(w,db(w),color='#0865ac',lw=3,label='实际曲线')
ax.plot(x,y,'--',color='#d45313',lw=2.4,label='渐近线（手绘近似）')
ax.scatter(x[1:-1],y[1:-1],color='#d45313',zorder=4)
ax.scatter(x[1:-1],db(x[1:-1]),color='#0865ac',zorder=4)
for a,b,t in [(.27,36,'−20 dB/dec'),(4.5,21,'0 dB/dec'),(34,9,'−20 dB/dec'),(200,-13,'−40 dB/dec')]:
    ax.text(a,b,t,color='#ae400e',ha='center')
ax.legend(frameon=False)
ax.set_title('伯德幅频图  |  三个转折频率  2、10、100 rad/s',pad=14)
fig.tight_layout()
fig.savefig(Path(__file__).with_name('bode.png'),dpi=150)
print(db(x))
