from pathlib import Path
import matplotlib.pyplot as p
from math import log10
d=Path(__file__).parent
p.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'font.size':11})
x=[.1,1,3,6,60]
m=[-20,-40,-60,-40]
y=[20*log10(200)]
for a,b,k in zip(x,x[1:],m):y.append(y[-1]+k*log10(b/a))
print(y)
titles=['从 0.1 画到 1，下降 20 dB','在 1 遇到极点，斜率减 20','在 3 再遇极点，斜率减 20','在 6 遇到零点，斜率加 20']
fig,axs=p.subplots(2,2,figsize=(13,8),layout='constrained')
for i,ax in enumerate(axs.flat):
 ax.set(xscale='log',xlim=(.08,85),ylim=(-60,55),ylabel='L / dB',xlabel='ω / (rad/s)')
 ax.set_xticks([.1,1,3,6,10,60],['0.1','1','3','6','10','60'])
 ax.grid(which='both',color='#e3e9ef');ax.axhline(0,color='#718295')
 ax.set_title(f'{i+1}   '+titles[i],loc='left',color='#133957')
 for j in range(i+1):
  c='#c44412' if j==i else '#175978'
  ax.plot(x[j:j+2],y[j:j+2],'-o',color=c,lw=2.6,ms=5)
  ax.annotate(f'{m[j]}',((x[j]*x[j+1])**.5,(y[j]+y[j+1])/2),xytext=(7,6),textcoords='offset points',color=c,weight='bold')
  ax.annotate(f'{y[j+1]:.2f}',(x[j+1],y[j+1]),xytext=[(-6,-16),(-20,-5),(-6,-16),(-4,14)][j],ha='right',textcoords='offset points',color=c)
 ax.text(.12,46,'46.02')
fig.suptitle('幅频渐近线     /     橙色为新画的一段，粗体数字为斜率（dB/dec）',fontsize=15)
fig.savefig(d/'steps.png',dpi=135)
from PIL import Image
im=Image.open(d/'steps.png');im.thumbnail((720,480));im.save(d/'preview.png')

