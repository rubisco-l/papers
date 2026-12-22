"""Render MATLAB simulation and recorded PPI tables without re-testing."""
from pathlib import Path
import csv
import os
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
root = Path(os.environ["PPI_OUT"])
mpl.rcParams.update({"font.family":"Arial", "font.size":10, "axes.spines.top":False,
                     "axes.spines.right":False, "axes.spines.left":False, "axes.unicode_minus":False})
colors = ["#007c79","#bd542d","#735797"]


def read(name):
    """Load rows of a named result table."""
    with (root/name).open() as f:
        return list(csv.DictReader(f))


def finish(fig, name):
    """Save the rendered figure in raster and vector formats."""
    fig.savefig(root/(name+".png"), dpi=195, bbox_inches="tight")
    fig.savefig(root/(name+".svg"), bbox_inches="tight")
    plt.close(fig)


sim = read("simulation.csv")
fig, ax = plt.subplots(figsize=(8,3.3),layout="constrained")
for i, label in enumerate(["Post window starts +50 ms", "Post window starts +250 ms"]):
    ax.bar(np.arange(4)+.32*(i-.5),[float(r['PPI'])-float(r['matched']) for r in sim[i::2]],
           width=.31,color=colors[i],label=label)
ax.set_xticks(range(4),["Phase selection only","Full phase reset","Added ERP only","Reset, weak baseline"])
ax.set_ylabel("PPI minus matched shifts")
ax.axhline(0,color="#222",lw=.8)
ax.legend(loc="upper center",bbox_to_anchor=(.5,-.13),ncol=2,frameon=False)
ax.set_title("Simulation   /   A transient can also lower PPI",loc="left",weight="bold",pad=15)
finish(fig,"simulation")
rows = read("stats.csv")
fig, axes = plt.subplots(1,2,figsize=(10,4),sharey=True,layout="constrained")
for i, ax in enumerate(axes):
    sub = [r for r in rows if r["scope"]=="equal_rat" and r["group"]==["all","isolated"][i]]
    for j,r in enumerate(sub):
        lo,hi,mu,x,q=[float(r[k]) for k in ["lo","hi","matched","observed","q"]]
        ax.plot([lo-mu,hi-mu],[j,j],lw=6,color="#cad6df",solid_capstyle="round")
        ax.scatter(x-mu,j,color=colors[i],s=57,zorder=3)
        ax.text(1.02,j,f"q {q:.4f}",transform=ax.get_yaxis_transform(),va="center")
    ax.set_yticks(range(5),["0.5–1.5 Hz","1.5–4 Hz","4–8 Hz","2–8 Hz","1.5–4 Hz late"])
    ax.set_ylim(4.6,-.6)
    ax.set_xlabel("Observed PPI minus matched shift mean")
    ax.axvline(0,color="#567",lw=.9,ls="--")
    ax.set_title(["All BLA ripples","Isolated BLA ripples"][i],loc="left",weight="bold",color=colors[i])
fig.suptitle("Equal rat weights   /   Grey bars show central 95% of 10,000 matched shifts",weight="bold")
finish(fig,"summary")
fig,axes=plt.subplots(1,2,figsize=(9,6.7),sharey=True,sharex=True,layout="constrained")
for i,ax in enumerate(axes):
    sub=[r for r in rows if len(r['scope'])>6 and r['scope'].startswith('Rat') and r['band']=='1.5-4'
         and r['group']==['all','isolated'][i]]
    assert len(sub)==29
    for j,r in enumerate(sub):
        col=colors[['Rat08','Rat10','Rat11'].index(r['scope'][:5])]
        ax.plot([0,float(r['delta'])],[j,j],lw=1,color=col)
        ax.scatter(float(r['delta']),j,edgecolor=col,facecolor=col if float(r['q'])<.05 else "white",zorder=3)
    ax.set_yticks(range(29),[r['scope'] for r in sub],fontsize=8)
    ax.set_ylim(29,-1)
    ax.axvline(0,color="#567",lw=.9,ls="--")
    ax.set_xlabel("PPI minus matched shifts")
    ax.set_title(["All","Isolated"][i],loc="left",weight="bold")
fig.suptitle("1.5–4 Hz   /   Filled dots indicate lower PPI at session FDR < 0.05",weight="bold")
finish(fig,"sessions")
