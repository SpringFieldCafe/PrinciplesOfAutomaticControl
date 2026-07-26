from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
sns.set_theme(style='whitegrid',font='Microsoft YaHei',rc={'axes.unicode_minus':False})
w=np.logspace(-1,3,401)
a=-10*np.log10(1+(w/10)**2)
p=-np.degrees(np.arctan(w/10))
b,r='#16659b','#ce501e'
for i in range(3):
    f,x=plt.subplots(figsize=(8,3.25),layout='constrained')
    x.set(xscale='log',xlim=(.1,1000),xlabel='角频率 ω（rad/s）')
    x.set_xticks([.1,1,10,100,1000],['0.1','1','10','100','1000'])
    x.set_title(['①  原来的幅频曲线   K = 1','②  乘以 10，整条曲线上移 20 dB','③  两条相频曲线完全重合'][i],loc='left')
    x.axvline(10,color='gray',ls=':')
    x.set_ylabel('相位（°）' if i==2 else '幅值（dB）')
    if i<2:
        x.set(ylim=(-45,28),yticks=range(-40,21,10))
        x.plot(w,a,color=b,lw=2.5)
        if i:
            x.plot(w,a+20,color=r,lw=2.5)
            for t in [1,10,100]:
                y=-10*np.log10(1+(t/10)**2)
                x.annotate('',(t,y+20),(t,y),arrowprops=dict(arrowstyle='->',color='#304056',lw=2))
                x.text(t*1.12,y+9,'+20',fontsize=10)
        for j in range(i+1):
            y=-3.01+20*j
            x.scatter(10,y,color=[b,r][j])
            x.text(8,y+2 if j else y-6,['-3 dB','17 dB'][j],ha='right')
    else:
        x.set_yticks([0,-45,-90])
        x.plot(w,p,color=b,lw=4,label='K = 1')
        x.plot(w,p,color=r,ls='--',lw=2,label='K = 10')
        x.scatter(10,-45,color=r,zorder=5)
        x.text(13,-42,'-45°')
        x.legend()
    sns.despine()
    f.savefig(Path(__file__).with_name(f'step{i+1}.png'),dpi=140)
