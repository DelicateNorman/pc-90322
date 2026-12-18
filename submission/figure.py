"""Render the exponent and communication bounds in the paper."""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import ndtr

q=np.linspace(1/3,1/np.sqrt(5),601)
h=-q*np.log2(q)-(1-q)*np.log2(1-q)
g=(1+q)*np.log2(1+q)-q*np.log2(q)-2*q-np.log2(3)
G=np.log2(9/4)
H,J=h[0],h[-1]
C=np.log2(3/((1+np.sqrt(5))/2)**2)
assert np.allclose([-h[0]-g[0],-h[-1]-g[-1]],[G-H,C])
navy,teal,rust="#173750","#007772","#B34F25"
mpl.rcParams.update({"font.size":11,"text.color":navy,"axes.labelcolor":navy,
                     "axes.spines.top":False,"axes.spines.right":False,
                     "xtick.color":navy,"ytick.color":navy,"axes.edgecolor":"#b2c1c8"})
fig,(a,b)=plt.subplots(1,2,figsize=(11.8,4.3),layout="constrained")
def title(ax,t):
    ax.set_title(t,fontsize=13,loc="left",pad=14,color=navy,fontweight="bold")
    ax.grid(axis="y",alpha=.28)
    ax.set_axisbelow(True)
title(a,"Fidelity decay per target copy")
for x,l in [(H,"H"),(J,"J")]:
    a.axvline(x,color="#b9c8ce",ls=":")
    a.text(x,.323,l,ha="center",va="center",backgroundcolor="white")
a.plot([.84,H],[G-.84,G-H],lw=3,color=navy,label="Both optima")
a.plot(np.r_[h,1.06],np.r_[-h-g,C],color=teal,lw=3,label="Charlie sends nothing")
a.plot([H,1.06],[G-H,G-1.06],ls="--",color=rust,lw=2,label="Unrestricted lower bound")
a.set(xlim=(.84,1.06),ylim=(.10,.345),xlabel="GHZ copies per W target   n / m",ylabel="Exponent   −log₂(F) / m")
a.legend(frameon=False,fontsize=9,loc="lower left")
title(b,"Outbound communication at the threshold")
s=np.linspace(-1.25,1.25,501)
b.plot(s,ndtr(3*s/np.sqrt(2)),lw=3,color=teal)
b.scatter([0],[.5],color=rust,zorder=4)
b.annotate("At c m bits: at most ½",(0,.5),xytext=(-1.19,.68),arrowprops=dict(arrowstyle="->",color=rust))
b.set(xlim=(-1.25,1.25),ylim=(0,1.02),xlabel="Offset s in the cap   c m + s √m",ylabel="Upper bound on limiting fidelity")
fig.savefig("bounds.png",dpi=180)
fig.savefig("bounds.pdf")
