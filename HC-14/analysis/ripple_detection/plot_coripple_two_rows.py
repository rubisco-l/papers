#!/usr/bin/env python3
"""Plot observed and shift rates, showing individual session observations."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[2]
def read(path):
    with path.open(newline='') as f:return list(csv.DictReader(f))
def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,default=ROOT/'result/ripple_detection/coripple_excess_pre_post_20261130_01');p.add_argument('--output',type=Path,required=True);p.add_argument('--title',default='HPC–BLA overlap: observed and shift mean');a=p.parse_args();sf=a.input/'session_rates.csv';rf=a.input/'rat_rates.csv';sessions=read(sf);rats=read(rf);animals=list(dict.fromkeys(x['rat'] for x in sessions));assert len(animals)==3
    if a.output.exists():raise SystemExit('Output directory already exists')
    fig,axes=plt.subplots(2,3,figsize=(15.5,8.2),layout='constrained');checks=[]
    for col,rat in enumerate(animals):
        subset=[x for x in sessions if x['rat']==rat];ids=list(dict.fromkeys(x['session'] for x in subset));assert len(ids)==3;obs=[];excess=[]
        for session in ids:
            q=[next(x for x in subset if x['session']==session and x['period']==t) for t in ('pre','post')];o=[float(x['observed_rate']) for x in q];e=[float(x['excess_rate']) for x in q];obs.append(o);excess.append(e)
            axes[0,col].plot([0,1],o,'-o',color='#9fcde4',lw=1.5,ms=4,zorder=1)
            axes[1,col].plot([0,1],e,'-o',color='#bbbbbb',lw=1.3,ms=4,mfc='white',zorder=1)
        rs=[next(x for x in rats if x['rat']==rat and x['period']==t) for t in ('pre','post')];actual=[float(x['observed_mean_rate']) for x in rs];null=[float(x['chance_mean_rate']) for x in rs];delta=[float(x['excess_mean_rate']) for x in rs];assert np.allclose(np.mean(obs,axis=0),actual) and np.allclose(np.mean(excess,axis=0),delta);checks.append({'rat':rat,'observed_mean':actual,'shift_mean':null,'excess_mean':delta})
        top=axes[0,col];top.plot([0,1],actual,'-o',color='#005aaf',lw=2.8,ms=7,zorder=3);top.plot([0,1],null,'--s',color='#c7520d',lw=2.8,ms=6,zorder=3);top.set_title(rat,fontsize=14,fontweight='bold');top.set_ylabel('Pairs / clean NREM hour');top.set_ylim(bottom=0)
        bottom=axes[1,col];bottom.axhline(0,color='#888',lw=1,ls=':',zorder=0);bottom.plot([0,1],delta,'-D',color='#222',lw=2.8,ms=6,zorder=3);bottom.set_ylabel('Observed − shift mean / hour')
        for ax in (top,bottom):ax.set_xticks([0,1],['Pre','Post']);ax.set_xlim(-.15,1.15);ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False)
    fig.suptitle(a.title,fontsize=16,fontweight='bold');fig.legend(handles=[Line2D([0],[0],color='#9fcde4',lw=1.5,marker='o',label='Session observed'),Line2D([0],[0],color='#005aaf',lw=2.8,marker='o',label='Rat observed mean'),Line2D([0],[0],color='#c7520d',lw=2.8,ls='--',marker='s',label='Rat shift mean'),Line2D([0],[0],color='#bbb',lw=1.3,marker='o',mfc='white',label='Session difference'),Line2D([0],[0],color='#222',lw=2.8,marker='D',label='Rat mean difference')],loc='outside lower center',ncol=3,frameon=False,fontsize=10)
    a.output.mkdir(parents=True);fig.savefig(a.output/'coripple_two_rows.png',dpi=180,facecolor='white');plt.close(fig);sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest();(a.output/'provenance.json').write_text(json.dumps({'input_sha256':{str(x):sha(x) for x in [sf,rf,Path(__file__)]},'title':a.title,'baseline':'epoch','state':'NREM','rat_mean':'equally weighted mean of session-specific rates','y_axis':'different ranges across rats','checks':checks},indent=2)+'\n');print('Figure saved; session means verified')
if __name__=='__main__':main()
