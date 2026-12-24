"""Regenerate the two diagrams in the mutual-fall paper with Matplotlib."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent
ink,green,orange="#213748","#04786a","#ac512c"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"text.color":ink,
                     "svg.hashsalt":"mutual-fall","axes.edgecolor":"#91a4aa"})


def recoil():
    fig,ax=plt.subplots(figsize=(7.2,2.2))
    for y,r,title in [(1,6,"Release"),(0,3,"Crossing")]:
        left,right=-r/3,2*r/3
        ax.plot([left,right],[y,y],color="#b6c4c8",linewidth=1.2)
        ax.scatter(left,y,s=195,color=green,zorder=3)
        ax.scatter(right,y,s=100,color=orange,zorder=3)
        ax.text(-2.5,y,title,va="center",ha="right",weight="bold")
    ax.plot([0,0],[-.28,1.2],ls=":",color=ink)
    ax.text(0,1.36,"Centre of mass",ha="center",fontsize=9)
    for x,u,col in [(-2,-1,green),(4,2,orange)]:
        ax.annotate("",xy=(u,.13),xytext=(x,.87),arrowprops=dict(arrowstyle="-|>",color=col,lw=1.7))
    for x in (-2,-1,0,2,4): ax.text(x,-.27,str(x),ha="center")
    ax.text(-2,1.27,"Mass 2",color=green,ha="center")
    ax.text(4,1.27,"Mass 1",color=orange,ha="center")
    ax.set(xlim=(-3.9,4.6),ylim=(-.45,1.6))
    ax.axis("off")
    fig.savefig(OUT/"recoil.svg",bbox_inches="tight",pad_inches=.03,metadata={"Date":None})
    plt.close(fig)


def propagation():
    fig,ax=plt.subplots(figsize=(7.2,1.72))
    stages=["Source 1\nposition","Source density\nat site 3","Potential\nat site 3","Potential\nat site 4","Potential\nat site 5","Body 2\nposition"]
    layers=[1,1,2,3,4,5]
    for k,(s,n) in enumerate(zip(stages,layers)):
        color=green if k<2 or k==5 else ink
        ax.text(k,.57,s,ha="center",va="center",fontsize=9,color=color)
        ax.text(k,-.18,f"Layer {n}",ha="center",fontsize=8.5,color=color)
        ax.scatter(k,.11,s=45,color=color,zorder=2)
        if k<len(stages)-1:
            ax.annotate("",xy=(k+.91,.11),xytext=(k+.09,.11),arrowprops=dict(arrowstyle="->",color="#889aa0"))
    ax.set(xlim=(-.55,5.55),ylim=(-.28,.88))
    ax.axis("off")
    fig.savefig(OUT/"response_path.svg",bbox_inches="tight",pad_inches=.04,metadata={"Date":None})
    plt.close(fig)


if __name__=="__main__":
    recoil()
    propagation()
