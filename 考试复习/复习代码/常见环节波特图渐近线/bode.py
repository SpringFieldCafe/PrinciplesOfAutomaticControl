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
