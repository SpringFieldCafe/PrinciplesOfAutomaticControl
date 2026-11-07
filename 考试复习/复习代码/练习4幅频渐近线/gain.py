from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
sns.set_theme(style='whitegrid',font='Microsoft YaHei',rc={'axes.unicode_minus':False})
f,x=plt.subplots(figsize=(8,4),layout='constrained')
w=np.array([1,2,10,100,1000])
k=np.array([-20,-40,-20,-40])
y=np.r_[40,40+np.cumsum(k*np.diff(np.log10(w)))]
x.semilogx(w,y,'o-',lw=2.8,color='#11679b')
x.set(xlim=(.8,1350),ylim=(-65,55),xlabel='角频率 ω（rad/s）',ylabel='幅值（dB）')
x.set_xticks(w,w)
x.axhline(0,color='#657487',lw=1)
for a,b in zip(w,y): x.annotate(f'{b:.0f} dB',(a,b),xytext=(0,10),textcoords='offset points',ha='center',fontsize=10)
for i,s in enumerate(k):x.annotate(str(s),(np.sqrt(w[i]*w[i+1]),np.mean(y[i:i+2])),xytext=(0,-20),textcoords='offset points',ha='center',color='#b54910',weight='bold')
x.set_title('练习 4    幅频渐近线（橙色数字为斜率，单位 dB/dec）',loc='left')
sns.despine()
f.savefig(Path(__file__).with_name('gain.png'),dpi=130)
print(y)
