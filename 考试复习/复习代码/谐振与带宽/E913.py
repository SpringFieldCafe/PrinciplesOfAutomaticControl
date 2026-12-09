from pathlib import Path
import numpy as np
import matplotlib.pyplot as p
p.rcParams['font.sans-serif']=['Microsoft YaHei']
p.rcParams['axes.unicode_minus']=False
w=np.geomspace(1,50,1500)
T=150/(150-w*w+5j*w)
f,(a,b)=p.subplots(2,1,figsize=(8,5),sharex=True,layout='constrained')
a.plot(w,20*np.log10(abs(T)))
b.plot(w,np.angle(T,deg=True))
