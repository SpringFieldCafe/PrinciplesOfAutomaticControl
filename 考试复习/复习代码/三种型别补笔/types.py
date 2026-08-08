from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

out = Path(__file__).resolve().parent
sns.set_theme(style="white",font="Microsoft YaHei")
ink,red,blue="#183249","#d95019","#146c92"
fig,axes=plt.subplots(1,3,figsize=(13,5))
fig.subplots_adjust(left=.02,right=.98,top=.76,bottom=.17)
fig.text(.04,.89,"奈奎斯特补笔   /   沿箭头顺时针走",fontsize=21,color=ink,weight="bold")
for n,a in enumerate(axes,1):
    a.set(xlim=(-1.48,1.48),ylim=(-1.32,1.32),aspect="equal")
    a.axis("off")
    a.set_title(f"{n} 型     {180*n}°",color=ink,fontsize=17)
    a.axhline(0,color="#bbc8d2",lw=1)
    a.axvline(0,color="#bbc8d2",lw=1)
    a.text(1.27,.05,"Re")
    a.text(.06,1.15,"Im")
    for j in range(n):
        t=np.linspace(n*np.pi/2-j*np.pi,n*np.pi/2-(j+1)*np.pi,301)
        z=np.exp(1j*t)
        color=blue if j==2 else red
        sns.lineplot(ax=a,x=z.real,y=z.imag,sort=False,estimator=None,color=color,lw=3.4,ls="--" if j==2 else "-")
        for k in ([85,225] if j!=2 else [145]):
            a.annotate("",(z[k].real,z[k].imag),(z[k-14].real,z[k-14].imag),arrowprops=dict(arrowstyle="-|>",mutation_scale=22,lw=2,color=color))
    for x,y,label in [[(0,1,"起"),(0,-1,"止")],[(-1,0,"起止")],[(0,-1,"起"),(0,1,"止")]][n-1]:
        a.scatter(x,y,s=52,color=ink,zorder=6)
        a.text(x-.12,y+.12 if not y else y*(.77 if n==3 else 1),label,ha="right",va="center",color=ink)
    a.text(0,-1.29,["右半圈","从左端出发，绕一整圈","一整圈后，再走左半圈"][n-1],ha="center",color=ink,fontsize=13)
fig.text(.05,.045,"正增益，沿虚轴向上绕开原点。圆弧按方向示意，半径已缩小。3 型的蓝色虚线与第一段重合。",color=ink,fontsize=12)
for ext in ("png","pdf"):
    fig.savefig(out / ("types."+ext),dpi=160)

