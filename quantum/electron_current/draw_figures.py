"""Render the study figures with Matplotlib. Numerical plots read the released CSVs."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle
import numpy as np

ROOT=Path(__file__).resolve().parent
FIG=ROOT/"figures"
TEAL="#00776c"
INK="#183749"
CLAY="#ab4e30"
GREY="#8496a1"
plt.rcParams.update({"font.size":9.5,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.edgecolor":GREY,"axes.labelcolor":INK,"text.color":INK,
                     "xtick.color":INK,"ytick.color":INK,"svg.hashsalt":"hajduch-current",
                     "font.family":"DejaVu Sans"})


def data(name,directory="results"):
    with (ROOT/directory/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def save(fig,name):
    fig.savefig(FIG/(name+".svg"),bbox_inches="tight",pad_inches=.06,metadata={"Date":None})
    plt.close(fig)


def arrow(ax,start,end,color,style="-|>",width=1.7):
    ax.add_patch(FancyArrowPatch(start,end,arrowstyle=style,mutation_scale=13,
                                 color=color,linewidth=width,shrinkA=1,shrinkB=1))


def make_geometry():
    fig,ax=plt.subplots(figsize=(6.6,2.7))
    for s,col in [(1,INK),(.5,TEAL)]:
        ax.add_patch(Rectangle((-s,-s),2*s,2*s,fill=False,edgecolor=col,linewidth=2))
        for x,y in [(1,1),(1,-1),(-1,-1),(-1,1)]:
            ax.scatter([s*x],[s*y],s=37,c=col,zorder=3)
        arrow(ax,(.28*s,s),(-.26*s,s),col)
    for x,y in [(1,1),(1,-1),(-1,-1),(-1,1)]:
        ax.plot([x*.5,x],[y*.5,y],ls="--",color=GREY)
    ax.plot(0,0,"+",color=GREY)
    ax.text(1.36,.77,"Wide path",color=INK,weight="bold")
    ax.text(1.36,.54,"Area A and hopping energy t")
    ax.text(1.36,.15,"Compact path",color=TEAL,weight="bold")
    ax.text(1.36,-.08,"Area χA and hopping energy ht")
    ax.text(1.36,-.53,"Dashed links mix the paths.\nFlux passes through their common plane.",va="top")
    ax.set(xlim=(-1.2,4.24),ylim=(-1.16,1.16),aspect="equal")
    ax.axis("off")
    save(fig,"two_rings")


def make_response():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.0,2.85),layout="constrained")
    rows=data("polygon_refinement")[:9]
    ns=[int(r["N"]) for r in rows]
    a.plot(ns,[float(r["moment_lo"]) for r in rows],color=TEAL,marker="o",ms=3.5)
    a.axhline(1,color=INK,ls=":",lw=1)
    a.set_xscale("log",base=2)
    a.set(xticks=[4,16,64,256,1024],xticklabels=["4","16","64","256","1024"],
          xlabel="Vertices per ring",ylabel="Orbital moment / Bohr magneton",ylim=(.43,1.055))
    a.set_title("Equal mass on both paths",fontsize=10.5)
    a.grid(axis="y",alpha=.22)
    p=np.linspace(0,.5,51)
    for h,col in [(1,CLAY),(4,TEAL),(8,INK)]:
        b.plot(p,1+p*(h/4-1),color=col,label=f"h = {h}")
    b.set(xlabel="Compact occupation p",ylabel="Moment / wide-path moment",xlim=(0,.5))
    b.set_title("Compact area = ¼ of wide area",fontsize=10.5)
    b.legend(frameon=False,fontsize=8.5)
    b.grid(axis="y",alpha=.22)
    save(fig,"current_response")


def make_fields():
    fig,(a,b)=plt.subplots(2,1,figsize=(7.2,4.3),sharex=True,layout="constrained",
                           gridspec_kw={"height_ratios":[.85,1.15]})
    rows=data("fan_fields","inputs")
    B=np.array([float(r["B_T"]) for r in rows])
    a.errorbar(B,[float(r["raw_ppt"]) for r in rows],yerr=[float(r["stat_u_ppt"]) for r in rows],
               color=GREY,fmt="o",capsize=2,ms=4)
    a.axhline(0,color=GREY,lw=.7)
    a.set_ylabel("Before correction\n(parts per trillion)")
    a.set_title("Eleven field settings in the Fan electron measurement",fontsize=11)
    corrected=data("fan_corrected_fields")
    b.errorbar(B,[float(r["corrected_ppt"]) for r in corrected],
               yerr=[float(r["u_hi_ppt"]) for r in corrected],fmt="o",
               color=INK,capsize=2.3,ms=4,label="Corrected field values")
    constant,fit=data("fan_field_fits")[:2]
    grid=np.linspace(B.min(),B.max(),160)
    x=grid**2-25
    line=float(fit["intercept_ppt"])+float(fit["slope_ppt_per_T2"])*x
    sd=np.sqrt(float(fit["intercept_u_hi"])**2+x*x*float(fit["slope_u_hi"])**2+
               2*x*float(fit["intercept_slope_cov"]))
    b.fill_between(grid,line-sd,line+sd,color=TEAL,alpha=.15)
    b.plot(grid,line,color=TEAL,label="Quadratic fit ± 1 s.e.")
    b.axhline(float(constant["intercept_ppt"]),color=CLAY,ls="--",label="Constant fit")
    b.set(xlabel="Magnetic field (tesla)",ylabel="After correction\n(parts per trillion)")
    b.legend(loc="lower right",ncol=3,fontsize=7.2,frameon=False)
    b.set_ylim(-1.05,1)
    for ax in (a,b): ax.grid(axis="y",alpha=.22)
    save(fig,"measured_fields")


def make_spin():
    fig,ax=plt.subplots(figsize=(6.6,2.2))
    for x in range(3):
        ax.plot([x,x],[0,2],color="#cdd8dc",lw=.8)
        ax.plot([0,2],[x,x],color="#cdd8dc",lw=.8)
        for y in range(3): ax.plot(x,y,".",color=GREY)
    for c,start,mid,end in [(INK,(.04,.01),(1,.01),(1,.96)),(TEAL,(.01,.04),(.01,1),(.96,1))]:
        arrow(ax,start,mid,c)
        arrow(ax,mid,end,c)
    ax.text(.38,.45,"Φ",fontsize=15)
    ax.text(2.35,1.62,"Two orders of transport",weight="bold")
    ax.text(2.35,1.17,"One step on each axis reaches\nthe same corner.")
    ax.text(2.35,.48,"The phase difference measures flux.\nThe spin term uses this difference.")
    ax.set(aspect="equal",xlim=(-.2,5.75),ylim=(-.18,2.2))
    ax.axis("off")
    save(fig,"spin_plaquette")


if __name__=="__main__":
    FIG.mkdir(exist_ok=True)
    make_geometry()
    make_response()
    make_fields()
    make_spin()
