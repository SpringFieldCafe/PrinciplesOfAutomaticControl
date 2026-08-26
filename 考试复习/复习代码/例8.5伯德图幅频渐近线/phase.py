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
