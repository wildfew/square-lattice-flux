"""Plot analytic Harper branches at the three reference fields."""
from pathlib import Path
import math
import os
import tempfile
import numpy as np

with tempfile.TemporaryDirectory() as temp:
    os.environ["MPLCONFIGDIR"] = temp
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "font.family": "DejaVu Sans",
                         "axes.edgecolor": "#B2BFC8", "axes.linewidth": .8,
                         "text.color": "#152F43", "axes.labelcolor": "#345365",
                         "xtick.color": "#496678", "ytick.color": "#496678"})
    fig, axes = plt.subplots(1,3, figsize=(10.8,4.25), sharey=True)
    t = 4*np.sin(np.linspace(-np.pi/2,np.pi/2,801))
    v = np.arccos(t/np.sqrt(32))/3
    a = np.sqrt(4+np.sqrt(12+t))
    b = np.sqrt(4-np.sqrt(12+t))
    branches = [[-np.sqrt(4+t),np.sqrt(4+t)],
                sorted([np.sqrt(8)*np.cos(v-2*np.pi*j/3) for j in range(3)],
                       key=lambda z: z[400]),[-a,-b,b,a]]
    mus = [0,-1.30170167,-1.75587989]
    for j,(ax, ys) in enumerate(zip(axes,branches)):
        q = j+2
        ax.spines['right'].set_visible(False)
        ax.spines['top'].set_visible(False)
        ax.grid(axis="y",color="#E4EAEE",zorder=0,lw=.65)
        ax.set_axisbelow(True)
        ax.set_xlim(-4.12,4.12)
        ax.set_ylim(-3.14,3.14)
        ax.set_xticks([-4,-2,0,2,4])
        ax.set_yticks(range(-3,4))
        ax.set_title([r"$q=2$    Half filling",r"$q=3$    One third",r"$q=4$    One quarter"][j],
                     loc="left",fontsize=12,pad=12,weight="bold")
        if j:
            ax.axhspan(ys[0].max(),ys[1].min(),color="#DBF1E9",zorder=.6)
            ax.text(-3.7,mus[j]+.095,r"$\mu$",color="#855019",fontsize=11)
        for i,y in enumerate(ys):
            poly = [y*y-4,y**3-6*y,y**4-8*y*y+4][j]
            assert np.max(abs(poly-t)) < 1.e-11
            ax.plot(t,y,color="#154E84" if i==0 else "#7194A7",lw=2.6 if i==0 else 1.75,zorder=2)
        ax.axhline(mus[j],color="#AD6419",lw=1.3,ls=(0,(4,3)))
        if not j:
            ax.plot([-4],[0],"o",color="#B95519",ms=6,zorder=4,clip_on=False)
            ax.annotate("Band contact",xy=(-3.96,.02),xytext=(-1.6,.61),
                        arrowprops={"arrowstyle":"->","color":"#855019","lw":.9},
                        color="#855019",fontsize=10)
        ax.set_xlabel([r"$t=E^2-4$",r"$t=E^3-6E$",r"$t=E^4-8E^2+4$"][j],labelpad=6)
    axes[0].set_ylabel("Energy in hopping units")
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    fig.legend(handles=[Line2D([],[],color="#154E84",lw=2.6,label="Filled band"),
                        Line2D([],[],color="#7194A7",lw=1.75,label="Empty bands"),
                        Patch(facecolor="#DBF1E9",label="Gap at target filling"),
                        Line2D([],[],color="#AD6419",ls="--",label="Chemical potential")],
               loc="lower center", bbox_to_anchor=(.5,.003),frameon=False,ncol=4,fontsize=10)
    fig.subplots_adjust(left=.066,right=.982,top=.878,bottom=.244,wspace=.17)
    fig.savefig(Path(__file__).resolve().parents[1]/"figures"/"reference-bands.png",dpi=160)
