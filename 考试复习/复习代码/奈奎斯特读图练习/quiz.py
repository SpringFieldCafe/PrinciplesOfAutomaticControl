from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
sns.set_theme(style="whitegrid",font="Microsoft YaHei")
w=np.r_[0,np.geomspace(.001,1e5,5000)]
s=1j*w
