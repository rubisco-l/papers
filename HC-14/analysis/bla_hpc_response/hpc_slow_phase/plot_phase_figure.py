"""Draw standalone panels from the MATLAB exports and check the source tables."""
import csv
import os
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

out = Path(os.environ["PHASE_FIG"])
src = Path(os.environ["HC14_GROUP_OUTPUT"])
ink, teal, warm, blue = "#1a2c39", "#007f78", "#cf5629", "#3777af"
grey, faint = "#556977", "#ccd6dd"
rats = {"Rat08":teal, "Rat10":warm, "Rat11":"#7352a2"}
mpl.rcParams.update({"font.family":"Arial", "font.size":11, "text.color":ink,
    "axes.labelcolor":ink,"xtick.color":ink,"ytick.color":ink,"axes.edgecolor":ink,
    "axes.spines.right":False,"axes.spines.top":False,"axes.linewidth":.8,
    "pdf.fonttype":42,"svg.fonttype":"none","legend.frameon":False})


def read(path):
    """Read a MATLAB export as labelled records."""
    with path.open() as f:
        return list(csv.DictReader(f))


def save(fig, stem):
    """Keep all formats at identical physical size with live vector text."""
    for ext in ["png","pdf","svg"]:
        fig.savefig(out/f"{stem}.{ext}",dpi=400,facecolor="white")
    plt.close(fig)


def heading(fig, letter, title):
    """Set the panel label and short title in the upper margin."""
    fig.text(.037,.95,letter,weight="bold",fontsize=19,va="center")
    fig.text(.104,.95,title,weight="bold",fontsize=13,va="center")


meta = read(out/"example.csv")[0]
theta = float(meta["direction"])
dots = read(out/"directions.csv")
ref = [r for r in read(src/"session_stats.csv") if r["group"]=="all"
       and r["band"]=="1.5-4" and r["metric"]=="MRL"]
assert len(dots)==len(ref)==29 and sum(int(r["events"]) for r in ref)==32304
for a,b in zip(dots,ref):
    assert a["session"]==b["session"] and abs(float(a["phase"])-float(b["preferred_deg"]))<1e-7


def example():
    """Plot synchronous LFP and filtered traces in acquisition units."""
    ms,*traces=np.loadtxt(out/"trace.csv",delimiter=",",skiprows=1).T
    fig=plt.figure(figsize=(8.3,4.75))
    heading(fig,"A","BLA ripple during a hippocampal delta cycle")
    fig.text(.96,.95,meta["session"],ha="right",va="center",color=grey,fontsize=10)
    ax=fig.add_axes([.19,.155,.72,.705])
    ax.axvline(0,color=grey,lw=1,ls=(0,(3,3)))
    labels=["BLA LFP","BLA ripple","HPC LFP","HPC delta"]
    bands=["","100–300 Hz","","1.5–4 Hz"]
    for i,(y,unit,col) in enumerate(zip(traces,[1000,150,1000,500],[ink,warm,ink,teal])):
        mid=3-i
        z=mid+.245*y/unit
        ax.plot(ms,z,color=col,lw=[.72,.78,.72,1.55][i])
        ax.text(-636,mid+.05,labels[i],ha="right",va="center",weight="bold",color=col)
        ax.text(-636,mid-.17,bands[i],ha="right",va="center",color=grey,fontsize=9)
        ax.plot([622,622],[mid-.1225,mid+.1225],lw=1.5,c=ink,clip_on=False)
        ax.text(640,mid,str(unit),fontsize=9,va="center",color=grey)
    ax.text(622,3.4,"ADC",ha="left",fontsize=8,color=grey)
    ax.text(0,3.52,"Ripple peak",ha="center",fontsize=10,color=grey)
    ax.scatter(0,z[600],s=39,facecolor=teal,edgecolor="white",zorder=4)
    ax.annotate(f"{float(meta['phase']):.1f}°",xy=(0,z[600]),xytext=(72,.39),
                ha="left",color=teal,weight="bold",arrowprops=dict(arrowstyle="-",color=teal))
    ax.set(xlim=(-600,600),ylim=(-.59,3.54),yticks=[],xlabel="Time from BLA ripple peak (ms)")
    ax.spines["left"].set_visible(False)
    save(fig,"A_example")


def circular(method):
    """Draw either direction dots or relative rates with a common clockwise phase axis."""
    fig=plt.figure(figsize=(5.25,5.55))
    heading(fig,"B","Session phase preferences" if method==1 else "Phase-dependent BLA ripple rate")
    ax=fig.add_axes([.115,.18,.77,.67],projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.spines["polar"].set_visible(False)
    ax.set_xticks(np.arange(4)*np.pi/2,["0°  Peak","90°","180°  Trough","270°"])
    ax.tick_params(axis="x",pad=2,labelsize=10)
    ax.set_yticks([])
    ax.grid(False)
    rad=np.linspace(0,2*np.pi,721)
    for deg in range(0,360,30):
        ax.plot([np.deg2rad(deg)]*2,[0,1 if method==1 else 1.3],lw=.65,c="#e1e6e9",zorder=0)
    if method==1:
        ax.set_ylim(0,1.22)
        ax.plot(rad,0*rad+1,color="#879aa7",lw=1)
        placed=[]
        for row in sorted(dots,key=lambda d:float(d["phase"])):
            a=np.deg2rad(float(row["phase"]))
            # Displace crowded points radially only; preserve each exact angle.
            radius=next(r for r in [1,1.078,.922,1.156,.844,.766]
                        if all(abs(r*np.exp(1j*a)-p)>.076 for p in placed))
            placed.append(radius*np.exp(1j*a))
            ax.scatter(a,radius,s=40,facecolor=rats[row["rat"]],edgecolor="white",lw=.7,zorder=4)
        handles=[Line2D([],[],ls="",marker="o",color=c,label=k,ms=7) for k,c in rats.items()]
        note="One dot per session   ·   29 sessions, 3 rats"
    else:
        ax.set_ylim(0,1.36)
        a=np.deg2rad(phase)
        ax.bar(a,obs-1,bottom=1,width=np.deg2rad(19),color=np.where(obs>1,warm,blue),zorder=2)
        ax.fill_between(np.deg2rad(xx),ll,hh,color="#516476",alpha=.24,zorder=3)
        ax.plot(rad,0*rad+1,color=ink,ls=(0,(3,2)),lw=.9,zorder=4)
        for v in [.5,1.25]:
            ax.plot(rad,0*rad+v,color=faint,lw=.65,zorder=1)
        for v in [.5,1,1.25]:
            ax.text(np.deg2rad(317),v,f"{v:g}×",fontsize=9,ha="center",va="center",
                    bbox=dict(fc="white",ec="none",pad=.6),zorder=5)
        handles=[Patch(color=warm,label="Above 1×"),Patch(color=blue,label="Below 1×"),
                 Patch(color=faint,label="95% shift range")]
        note="Relative rate   ·   20° bins, 32,304 BLA ripples"
    ax.annotate("",xy=(np.deg2rad(theta),.78),xytext=(0,0),
                arrowprops=dict(arrowstyle="-|>",color=ink,lw=2,mutation_scale=15))
    ax.scatter(0,0,color=ink,s=12,zorder=5)
    ax.text(np.deg2rad(108),.50,f"{theta:.1f}°",fontsize=12,ha="center",weight="bold")
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,.065),ncol=3,
               fontsize=10,columnspacing=1.3,handlelength=1.1,handletextpad=.4)
    fig.text(.5,.04,note,ha="center",fontsize=10,color=grey)
    save(fig,"B1_directions" if method==1 else "B2_polar_rate")


example()
circular(1)
phase,obs,mu,lo,hi=np.loadtxt(out/"rates.csv",delimiter=",",skiprows=1).T
baseline=[r for r in read(src/"phase_profiles.csv") if r["scope"]=="equal_rat"
          and r["group"]=="all" and r["band"]=="1.5-4"]
np.testing.assert_allclose(np.array([[float(r[k]) for k in ("degrees","relative_rate","shift_rate")]
                                    for r in baseline]),np.column_stack((phase,obs,mu)),atol=1e-10,rtol=0)
xx=np.arange(0,361)
ll,hh=[v[np.minimum(xx//20,17)] for v in [lo,hi]]
circular(2)


def curve():
    """Plot occupancy-normalized rates with binwise shift limits and phase guide."""
    fig=plt.figure(figsize=(7.1,4.85))
    heading(fig,"C","BLA ripple rate across hippocampal delta phase")
    wave=fig.add_axes([.14,.742,.805,.085])
    wave.plot(xx,np.cos(np.deg2rad(xx)),color=teal,lw=1.6)
    wave.set(xlim=(0,360),ylim=(-1.2,1.2))
    wave.axis("off")
    for x,label in [(0,"Peak"),(180,"Trough"),(360,"Peak")]:
        wave.text(x,1.44,label,fontsize=10,ha="center",color=teal)
    ax=fig.add_axes([.14,.237,.805,.473])
    for x in [90,180,270]:
        ax.axvline(x,c="#dbe2e6",lw=.8,zorder=0)
    ax.fill_between(np.arange(0,361,20),np.r_[lo,lo[-1]],np.r_[hi,hi[-1]],
                    step="post",color="#d9e1e6",label="95% shift range")
    ax.axhline(1,color=grey,lw=1,ls=(0,(4,3)))
    ax.plot(phase,obs,"o-",lw=1.7,color=ink,ms=5.8,mec="white",mew=.7,label="All BLA ripples")
    ax.axvline(theta,color=warm,lw=1.3,ls=(0,(3,2)))
    ax.text(theta+5,1.307,f"{theta:.1f}°",color=warm,weight="bold",fontsize=10)
    ax.set(xlim=(0,360),ylim=(.75,1.35),xticks=np.arange(0,361,45),
           yticks=np.arange(.8,1.31,.1),xlabel="Hippocampal delta phase (°)",ylabel="Relative ripple rate")
    ax.tick_params(labelsize=10)
    h,l=ax.get_legend_handles_labels()
    fig.legend([h[1],h[0],Line2D([],[],ls="--",c=warm)], [l[1],l[0],"Preferred phase"],
               loc="lower center",bbox_to_anchor=(.53,.009),fontsize=10,ncol=3)
    save(fig,"C_phase_rate")


curve()
print("Verified 29 directions, 32,304 events and 18 observed and shift means.")
