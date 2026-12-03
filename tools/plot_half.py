"""Generate the uniform-detuning figure from the recorded Bloch diagnostics."""
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
lines = (ROOT/"verification/dirac-sites.txt").read_text(encoding="utf8").splitlines()
data = np.array([[float(x) for x in l.split()] for l in lines if l.split()[0].isdigit()])
n = data[:,0]
c = float(lines[0].split()[2].rstrip("."))
b = np.pi/n
assert np.max(abs(data[:,1]-b)) < .0000001
with TemporaryDirectory() as temp:
    os.environ["MPLCONFIGDIR"] = temp
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size":11,"font.family":"DejaVu Sans",
        "text.color":"#193448","axes.edgecolor":"#A6BAC6","axes.labelcolor":"#193448",
        "xtick.color":"#415E70","ytick.color":"#415E70"})
    fig, (a,bx) = plt.subplots(1,2,figsize=(10.2,3.9))
    for ax in (a,bx):
        ax.spines["right"].set_visible(False)
        ax.spines["top"].set_visible(False)
        ax.grid(axis="y",color="#DEE7ED",lw=.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=3)
    a.set_title("A    Coefficient of the cusp",loc="left",fontsize=13,pad=12)
    a.axhline(c,color="#B45521",lw=1.5,ls="--")
    a.scatter([0],[c],facecolor="white",edgecolor="#B45521",s=47,zorder=4,lw=1.5)
    a.text(.03,c+.0013,"Limit  0.18716",color="#97421C",fontsize=10)
    a.scatter(np.sqrt(b),data[:,2],color="#165B82",s=34,zorder=3)
    a.set(xlim=(-.02,.67),ylim=(.149,.193),xlabel=r"$\sqrt{b}$  (flux angle in radians)",
          ylabel=r"$\Delta_2\,/\,b^{3/2}$")
    a.set_yticks([.15,.16,.17,.18,.19])
    bx.set_title("B    Cost per unit defect",loc="left",fontsize=13,pad=12)
    bx.set_xscale("log",base=2)
    x = np.geomspace(n.min(),n.max(),160)
    bx.plot(x,2*c*np.sqrt(x/np.pi),color="#B45521",lw=1.5,ls="--",label=r"Leading term  $2c/\sqrt{b}$")
    bx.scatter(n,data[:,3],color="#165B82",s=34,zorder=3,label="Bloch samples")
    bx.set(xlabel=r"$\pi/b$  (larger values approach $\pi$ flux)",ylabel=r"$\Delta_2\,/\,(1-\cos b)$",
           xlim=(7,288),ylim=(.25,3.75))
    bx.set_xticks(n,labels=[str(int(j)) for j in n])
    bx.legend(frameon=False,loc="upper left",fontsize=10)
    fig.subplots_adjust(left=.087,bottom=.20,right=.982,top=.86,wspace=.29)
    fig.savefig(ROOT/"figures"/"dirac-response.png",dpi=160)
