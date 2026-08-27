from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
sns.set_theme(style='whitegrid',font='Microsoft YaHei',rc={'axes.unicode_minus':False})
f,x=plt.subplots(figsize=(9,4.6),layout='constrained')
w=np.geomspace(.1,1000,1500)
def ramp(b):
 return 45*np.clip(1+np.log10(w/b),0,2)
p=-90-ramp(2)+ramp(10)-np.degrees(np.arctan2(.6*w/50,1-(w/50)**2))
x.set_xscale('log')
x.set(xlim=(.1,1000),ylim=(-292,-60),xlabel='角频率 ω（rad/s）',ylabel='相位 φ（°）',yticks=[-90,-135,-180,-225,-270])
t=[.1,.2,1,2,10,20,50,100,1000]
x.set_xticks(t,list(map(str,t)))
for b in (2,10,50):
 x.axvline(b,ls='--',color='#df762e',lw=1.3)
 x.scatter(b,np.interp(b,w,p),color='#df762e',zorder=5,s=55)
x.plot(w,p,color='#165788',lw=3)
x.set_title('例 8.5    对数相频特性（近似画法）',loc='left')
sns.despine()
f.savefig(Path(__file__).with_name('phase.png'),dpi=120)
