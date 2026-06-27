from pathlib import Path
OUT = Path(__file__).resolve().parent
import numpy as np, seaborn as sns, matplotlib.pyplot as plt
sns.set_theme(style="whitegrid",font="Microsoft YaHei",rc={"axes.unicode_minus":False})
fig,axs=plt.subplots(1,2,figsize=(12,6))
