from pathlib import Path
import matplotlib.pyplot as p
from math import log10
d=Path(__file__).parent
p.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'font.size':11})
x=[.1,1,3,6,60]
m=[-20,-40,-60,-40]
y=[20*log10(200)]
for a,b,k in zip(x,x[1:],m):y.append(y[-1]+k*log10(b/a))
print(y)
