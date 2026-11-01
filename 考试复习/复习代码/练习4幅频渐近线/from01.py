from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
sns.set_theme(style='whitegrid',font='Microsoft YaHei',rc={'axes.unicode_minus':False})
w=np.array([.1,1,2,10,100,1000])
y=40-20*np.log10(w)
for a,k in [(2,-20),(10,20),(100,-20)]:y+=k*np.maximum(0,np.log10(w/a))
f,x=plt.subplots(figsize=(9,4.6),layout='constrained')
x.set_xscale('log')
x.set(xlim=(.1,1000),ylim=(-65,76),xlabel='角频率 ω（rad/s）',ylabel='幅值（dB）')
x.set_xticks(w,['0.1','1','2','10','100','1000'])
x.axvspan(.1,1,color='#e3f3fc')
x.axhline(0,color='#738091',lw=1)
x.plot(w,y,color='#11679b',lw=3)
x.scatter(w,y,color=['#11679b','#d55a15']+['#11679b']*4,s=48,zorder=4,clip_on=False)
for i,(a,b) in enumerate(zip(w,y)):
 x.annotate(f'{b:.0f} dB',(a,b),xytext=(0,10),textcoords='offset points',ha='left' if i==0 else 'right' if i==5 else 'center',color='#b5420a' if i==1 else '#164569')
x.set_title('练习 4    幅频渐近线从 0.1 rad/s 开始',loc='left')
sns.despine()
f.savefig(Path(__file__).with_name('from01.png'),dpi=125)
print(y)
