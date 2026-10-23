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
