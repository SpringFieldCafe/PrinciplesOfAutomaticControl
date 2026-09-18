"""Seaborn figures for the Nyquist contour of 1/s."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyArrowPatch
import numpy as np
import seaborn as sns

out = Path(__file__).parent
ink, teal, orange, blue, gray = '#183147','#007876','#C34B15','#4C67AC','#768795'
sns.set_theme(style='white',font='Microsoft YaHei',rc={'mathtext.fontset':'stix','text.color':ink})
def label(p, text, c=ink, size=15, ha='center'):
    ax.text(p.real,p.imag,text,ha=ha,va='center',fontsize=size,color=c,zorder=10)
def line(z,c,lw=2.7,ls='-',order=3):
    z=np.asarray(z,dtype=complex)
    sns.lineplot(x=z.real,y=z.imag,sort=False,estimator=None,errorbar=None,ax=ax,
                 color=c,lw=lw,ls=ls,zorder=order)
def arrow(z,w,c,scale=19,lw=2.3):
    ax.add_patch(FancyArrowPatch((z.real,z.imag),(w.real,w.imag),
        arrowstyle='-|>',mutation_scale=scale,shrinkA=0,shrinkB=0,color=c,lw=lw,zorder=6))
def dot(z,c,r=64):
    ax.scatter(z.real,z.imag,color=c,s=r,zorder=7,edgecolors='white',linewidths=1)
def u(t):return np.exp(1j*np.deg2rad(t))
def arc(radius,a,b,c,marks):
    line(radius*u(np.linspace(a,b,361)),c)
    for theta in marks:
        h=6*np.sign(b-a)/radius
        arrow(radius*u(theta-h/2),radius*u(theta+h/2),c)
def axes(left=-.68,right=1.63):
    ax.set(xlim=(left,right),ylim=(-1.39,1.39),aspect='equal')
    ax.axis('off')
    arrow(left+.03,right-.04,gray,13,1.1)
    arrow(-1.31j,1.32j,gray,13,1.1)
    label(right-.11-.115j,'Re',gray,12)
    label(-.115+1.28j,'Im',gray,12)
def base():
    f,aa=plt.subplots(1,2,figsize=(11.4,6.5))
    f.subplots_adjust(left=.022,right=.978,bottom=.108,top=.893,wspace=.045)
    f.add_artist(plt.Line2D([.5,.5],[.13,.95],color='#DFE6E9',lw=1,transform=f.transFigure))
    return f,aa
def export(name):
    fig.savefig(out/(name+'.png'),dpi=185,facecolor='white')
    pdf.savefig(fig)
    plt.close(fig)

with PdfPages(out/'nyquist_detour.pdf') as pdf:
    fig,aa=base()
    for i,ax in enumerate(aa):
        ax.set_title(['$s$ 平面　沿虚轴向上',' $1/s$ 平面　沿补笔向下'][i],fontsize=18,pad=6)
        axes()
        r=.20
        outer,inner=(orange,blue) if i else (blue,orange)
        arc(1,90,-90,outer,[54,-48])
        arc(r,-90,90,inner,[0])
        for sign in [-1,1]:
            line([sign*1j*r,sign*1j],teal)
            arrow(sign*.6j-.07j,sign*.6j+.07j,teal)
            dot(sign*1j,outer,47)
            dot(sign*1j*r,inner,47)
            s='+' if sign==1 else '-'
            label(-.09+sign*1j,'$'+s+('j/\\varepsilon' if i else 'jR')+'$',outer,16,'right')
            label(-.09+sign*r*1j,'$'+s+('j/R' if i else 'j\\varepsilon')+'$',inner,16,'right')
        label(1.09+.115j,'$1/\\varepsilon$' if i else '$R$',outer,17,'left')
        if not i:
            ax.scatter(0,0,s=74,color=ink,marker='x',lw=2,zorder=8)
            label(-.39+.085j,'极点',ink,12,'right')
        else:
            label(-.12-.078j,'$O$')
        label(.57+.14j,'顺时针',outer,14)
        label(.55-.15j,'逆时针',inner,13)
        line([.37-.15j,.26-.095j],inner,1.2)
    for x,c,txt in [(.09,teal,'虚轴上的两段'),(.38,orange,'绕开极点的小圆弧及其像'),(.74,blue,'外侧大圆弧及其像')]:
        fig.add_artist(plt.Line2D([x-.044,x-.009],[.062,.062],color=c,lw=3,transform=fig.transFigure))
        fig.text(x,.062,txt,color=c,va='center',size=13)
    export('nyquist_full')
    fig,aa=base()
    for i,ax in enumerate(aa):
        d=1-2*i
        ax.set_title(['$s$ 原点放大　逆时针','$w=1/s$ 补笔　顺时针'][i],fontsize=18,pad=6)
        axes(-.8,1.83)
        arc(1,-90*d,90*d,orange,[-62*d,46*d])
        for s in [-1,1]:
            if not i:
                line([1j*s,1.265j*s],teal)
                arrow(1.14j*s-.065j,1.14j*s+.065j,teal,16)
            else:
                line([1j*s,.08j*s],teal)
                arrow(.68j*s-.075j,.68j*s+.075j,teal,16)
        for a,name,coord in zip([-90,0,90],['A','B','C'],[['-j\\varepsilon','\\varepsilon','+j\\varepsilon'],['+j/\\varepsilon','1/\\varepsilon','-j/\\varepsilon']][i]):
            p=u(a*d)
            dot(p,orange)
            label(p+(-.095 if a else .08+.125j*d),'$'+name+("'" if i else "")+'\\; '+coord+'$',orange,15,'right' if a else 'left')
        p,q=u(-36*d),u(-20*d)
        line([0,p],ink,1.7)
        line([0,q],gray,1.5,'--')
        line(.32*u(np.linspace(0,-36*d,36)),blue,2)
        label(.54*u(-9*d),'$-\\theta$' if i else '$\\theta$',blue,16)
        line(.67*u(np.linspace(-36*d,-20*d,20)),orange,3)
        label(.80*u(-28*d),'$-d\\theta$' if i else '$d\\theta$',orange,14)
        arrow(p,p+.47j*d*p,ink,18,2.3)
        dot(p,ink,78)
        dot(q,gray,54)
        label(p+.47j*d*p+.05,'$dw$' if i else '$ds$',ink,16,'left')
        label(p+.09-.08j*d,"$P'$" if i else "$P$",ink,16)
        label(-.112-.08j,'$O$')
        if not i:ax.scatter(0,0,s=68,color=ink,marker='x',lw=2,zorder=8)
    fig.text(.5,.054,'实线为当前半径，虚线为转过一小步后的半径。黑箭头表示切线方向，角度增量已放大。',ha='center',size=13,color=ink)
    export('nyquist_zoom')
