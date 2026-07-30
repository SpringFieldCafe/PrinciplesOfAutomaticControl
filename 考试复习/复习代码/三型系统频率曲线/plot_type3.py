from pathlib import Path
OUT = Path(__file__).resolve().parent
import numpy as np, matplotlib.pyplot as p
p.rcParams['font.family']='Microsoft YaHei'
f,ax=p.subplots(1,2,figsize=(10,4.7))
def z(w):
 s=1j*w
