from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
sns.set_theme(style='whitegrid',font='Microsoft YaHei',rc={'axes.unicode_minus':False})
w=np.array([.5,1,2,5,10,20,50,100,200])
y=np.zeros_like(w)
for i,(name,b,k) in enumerate([('比例环节 × 5',1,14),('积分环节 1/s',1,-20),('惯性环节',2,-20),('一阶微分环节',10,20),('二阶振荡环节',50,-40)],1):
 old=y.copy()
 y=y+(14 if i==1 else k*(np.log10(w) if i==2 else np.maximum(0,np.log10(w/b))))
 f,x=plt.subplots(figsize=(8.6,3.55),layout='constrained')
 x.set_xscale('log')
 x.set(xlim=(.46,220),ylim=(-82,30),xlabel='角频率 ω（rad/s）',ylabel='幅值（dB）')
 x.set_xticks(w,[f'{a:g}' for a in w])
 x.axhline(0,color='#7a8996')
 x.plot(w,old,'--',color='#89959e',lw=2,label='上一步' if i>1 else '0 dB 基准')
 x.plot(w,y,color='#11679b',lw=3,label='本步结果')
 v=y[w==b][0]
 x.axvline(b,color='#dc7429',ls=':',lw=1.5)
 x.scatter(b,v,color='#dc7429',s=60,zorder=5)
 x.annotate(f'({b}, {v:.0f} dB)',(b,v),xytext=(9,9),textcoords='offset points',color='#a0480c',fontsize=10)
 if i==1:x.annotate('+14 dB',(10,14),(10,-20),ha='center',arrowprops=dict(arrowstyle='->',color='#dc7429'))
 else:
  for j,(a,c,s) in enumerate([(.5,2,-20),(2,10,-40),(10,50,-20),(50,200,-60)][:i-1]):
   x.text(np.sqrt(a*c),np.mean([y[w==a],y[w==c]])-10,str(s),ha='center',color='#11679b',weight='bold')
 x.legend(loc='upper right',fontsize=9,ncol=2)
 x.set_title(f'{i}   加入{name}'+('' if i==1 else '     （斜率单位为 dB/dec）'),loc='left',fontsize=13)
 sns.despine()
 f.savefig(Path(__file__).with_name(f'add{i}.png'),dpi=115)
 plt.close(f)
print(y)

