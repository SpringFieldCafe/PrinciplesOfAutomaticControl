from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams.update({'font.sans-serif':['Microsoft YaHei'],'font.size':12})
w=np.logspace(-1,3,2000)
def db(x):
    s=1j*np.asarray(x)
