#!/usr/bin/env python3
"""Plot each session and equally weighted within-rat means; no statistical computation."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parents[2]

def rows(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--input',type=Path,default=ROOT/'result/ripple_detection/coripple_excess_pre_post_20261130_01')
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    session_file=args.input/'session_rates.csv'; rat_file=args.input/'rat_rates.csv'
    session_rows=rows(session_file); rat_rows=rows(rat_file)
    animals=list(dict.fromkeys(x['rat'] for x in session_rows)); assert len(animals)==3
    fig,axes=plt.subplots(1,3,figsize=(15.5,5.3),layout='constrained')
    palette=['#0072B2','#D55E00','#009E73']; means=[]
    for ax,rat in zip(axes,animals):
        subset=[x for x in session_rows if x['rat']==rat]; sessions=list(dict.fromkeys(x['session'] for x in subset)); assert len(sessions)==3
        observed=[]; chance=[]
        for session,color in zip(sessions,palette):
            pair=[next(x for x in subset if x['session']==session and x['period']==p) for p in ('pre','post')]
            obs=[float(x['observed_rate']) for x in pair]; null=[float(x['chance_rate']) for x in pair]; observed.append(obs);chance.append(null)
            ax.plot([0,1],obs,color=color,lw=1.6,marker='o',ms=5,zorder=2)
            ax.plot([0,1],null,color=color,lw=1.6,ls='--',marker='s',ms=4,mfc='white',zorder=2)
        obsmean=np.mean(observed,axis=0); nullmean=np.mean(chance,axis=0)
        for j,p in enumerate(('pre','post')):
            saved=next(x for x in rat_rows if x['rat']==rat and x['period']==p)
            assert np.isclose(obsmean[j],float(saved['observed_mean_rate'])) and np.isclose(nullmean[j],float(saved['chance_mean_rate']))
            means.append({'rat':rat,'period':p,'observed_mean_rate':obsmean[j],'chance_mean_rate':nullmean[j]})
        ax.plot([0,1],obsmean,color='#171717',lw=3,marker='o',ms=7,zorder=5)
        ax.plot([0,1],nullmean,color='#171717',lw=3,ls='--',marker='s',mfc='white',mew=1.4,ms=6,zorder=5)
        ax.set_title(rat,fontsize=14,fontweight='bold');ax.set_xticks([0,1],['Pre','Post']);ax.set_xlim(-.17,1.17);ax.set_ylim(bottom=0)
        ax.set_ylabel('Pairs / clean NREM hour');ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False)
        handles=[Line2D([0],[0],color=color,lw=2,label=s.replace(rat+'-','')) for s,color in zip(sessions,palette)]
        handles.append(Line2D([0],[0],color='#171717',lw=3,label='Rat mean'))
        ax.legend(handles=handles,title='Session date',loc='upper center',bbox_to_anchor=(.5,-.13),ncol=2,frameon=False,fontsize=9,title_fontsize=9)
    fig.suptitle('HPC–BLA overlap: sessions and rat means',fontsize=16,fontweight='bold')
    fig.legend(handles=[Line2D([0],[0],color='#333',lw=2,marker='o',label='Observed'),Line2D([0],[0],color='#333',lw=2,ls='--',marker='s',mfc='white',label='Shift mean')],loc='outside lower center',ncol=2,frameon=False)
    args.output.mkdir(parents=True,exist_ok=True);outfile=args.output/'observed_and_shift_by_session.png'
    if outfile.exists():raise SystemExit('Refusing to overwrite existing figure')
    fig.savefig(outfile,dpi=180,facecolor='white');plt.close(fig)
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    provenance={'input_sha256':{str(p):sha(p) for p in (session_file,rat_file,Path(__file__))},'nrem_only':True,'mean':'arithmetic mean of three session-specific rates; not pooled counts/exposure','shift':'mean across 999 shifts, from input','rate_units':'pairs per clean NREM hour','plotted_means':means,'note':'y-axis ranges differ across panels; sessions are repeated measures within three rats'}
    (args.output/'plot_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print('Verified session means and saved',outfile)
if __name__=='__main__':main()
