from pathlib import Path
OUT = Path(__file__).resolve().parent
import seaborn as sns,numpy as np,matplotlib.pyplot as plt
sns.set_theme(style='white',font='Microsoft YaHei')
f,axs=plt.subplots(1,3,figsize=(14,5.6))
