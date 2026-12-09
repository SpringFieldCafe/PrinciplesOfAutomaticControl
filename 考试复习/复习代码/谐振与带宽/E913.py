from pathlib import Path
import numpy as np
import matplotlib.pyplot as p
p.rcParams['font.sans-serif']=['Microsoft YaHei']
p.rcParams['axes.unicode_minus']=False
w=np.geomspace(1,50,1500)
T=150/(150-w*w+5j*w)
