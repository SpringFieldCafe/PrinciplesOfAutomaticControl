from pathlib import Path
import numpy as np, seaborn as sns, matplotlib.pyplot as plt
from PIL import Image
sns.set_theme(style="whitegrid",font="Microsoft YaHei")
w=np.unique(np.r_[0,np.geomspace(.0001,1e6,9000),np.sqrt(3),np.sqrt(5)])
s=1j*w
