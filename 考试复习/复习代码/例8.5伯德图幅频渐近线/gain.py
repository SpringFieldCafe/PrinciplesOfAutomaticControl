from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
sns.set_theme(style='whitegrid',font='Microsoft YaHei',rc={'axes.unicode_minus':False})
f,x=plt.subplots(figsize=(9,4.7),layout='constrained')
w=np.array([.5,2,10,50,200])
y=20*np.log10(5/w)
for b,k in [(2,-20),(10,20),(50,-40)]:
 y+=k*np.maximum(0,np.log10(w/b))
x.set_xscale('log')
x.set(xlim=(.45,230),ylim=(-62,32),xlabel='角频率 ω（rad/s）',ylabel='幅值（dB）')
x.set_xticks([.5,1,2,5,10,20,50,100,200],['0.5','1','2','5','10','20','50','100','200'])
x.axhline(0,color='#637386')
for b in w[1:-1]:x.axvline(b,ls='--',color='#d76a29',lw=1.3)
x.plot(w,y,color='#165788',lw=3)
x.scatter(w[1:-1],y[1:-1],color='#d76a29',zorder=4,s=55)
for i,k in enumerate([-20,-40,-20,-60]):
 x.text(np.sqrt(w[i]*w[i+1]),(y[i]+y[i+1])/2+6,str(k),ha='center',color='#165788',weight='bold',fontsize=14)
x.set_title('例 8.5    对数幅频渐近线（各段斜率单位为 dB/dec）',loc='left')
sns.despine()
f.savefig(Path(__file__).with_name('gain.png'),dpi=130)
