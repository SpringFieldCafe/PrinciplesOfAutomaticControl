from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
sns.set_theme(style="whitegrid",font="Microsoft YaHei")
f,axes=plt.subplots(7,2,figsize=(10,12))
f.subplots_adjust(left=.26,right=.96,top=.92,bottom=.065,wspace=.32,hspace=.55)
f.suptitle("典型环节的波特图渐近线",fontsize=21,weight="bold")
x=np.arange(-2,3)
for i,(name,g,n) in enumerate([
("比例","K=10",0),("积分","1/s",-1),("理想微分","s",1),("惯性","1/(1+s)",-1),("一阶微分","1+s",1),("二阶振荡",r"1/(s^2+2\zeta s+1)",-2),("二阶微分",r"s^2+2\zeta s+1",2)]):
 a,b=axes[i]
 a.text(-.36,.5,name+"\n$"+g+"$",transform=a.transAxes,ha="center",va="center",fontsize=13)
 for j,ax in enumerate((a,b)):
  y=(90*n*(np.clip((x+1)/2,0,1) if i>=3 else np.ones(5)) if j else 20*n*(x if i<3 else x.clip(0))+(20 if not i else 0))
  ax.set(xlim=(-2,2),xticks=x,xticklabels=["0.01","0.1","1","10","100"],ylim=(-210,210) if j else (-50,50),yticks=[-180,-90,0,90,180] if j else [-40,0,40])
  ax.tick_params(labelsize=9,pad=-3)
  ax.axhline(0,color="#97a5b2",lw=1)
  ax.plot(x,y,color=["#0969ae","#c34814"][j],lw=3)
  if not i: ax.set_title(["幅值  /  dB","相位  /  °"][j],fontsize=15)
  if not j: ax.text(.97,.82 if n<=0 else .13,("%+d"% (20*n) if n else "0")+" dB/dec",transform=ax.transAxes,ha="right",fontsize=10,color="#0969ae")
f.text(.59,.014,"角频率 ω（rad/s，对数轴）    转折频率取 1 rad/s",ha="center",fontsize=13)
f.savefig(Path(__file__).with_name("bode.png"),dpi=125)
