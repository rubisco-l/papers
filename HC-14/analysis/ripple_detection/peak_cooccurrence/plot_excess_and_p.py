#!/usr/bin/env python3
"""Plot observed and shift means, differences, and previously computed p values."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('run',type=Path);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--method',required=True);args=ap.parse_args()
    files=[args.run/'summary.csv',args.run/'rat_summary.csv',args.run/'rat_prepost_tests.csv'];raw,rat,tests=map(read,files);animals=list(dict.fromkeys(x['rat'] for x in rat));assert len(animals)==3
    if args.output.exists():raise SystemExit('Output directory already exists')
    fig=plt.figure(figsize=(15,17),layout='constrained');grid=fig.add_gridspec(6,3,height_ratios=[3,3,1.1,3,3,1.1]);audits=[]
    for block,region in enumerate(('HPC','BLA')):
        test=next(x for x in tests if x['denominator_region']==region and x['half_window_ms']=='50'); paired_p=float(test['p_exact_two_sided']);nrat=int(test['n_rats'])
        for col,animal in enumerate(animals):
            top=fig.add_subplot(grid[3*block,col]);bottom=fig.add_subplot(grid[3*block+1,col]);tax=fig.add_subplot(grid[3*block+2,col]);tax.axis('off');subset=[x for x in raw if x['rat']==animal and x['denominator_region']==region and x['half_window_ms']=='50'];ids=list(dict.fromkeys(x['session'] for x in subset));assert len(ids)==3;observations=[];differences=[];p_rows=[]
            for session in ids:
                pair=[next(x for x in subset if x['session']==session and x['period']==t) for t in ('pre','post')];obs=np.array([float(x['observed_fraction']) for x in pair])*100;sh=np.array([float(x['shift_mean_fraction']) for x in pair])*100;difference=obs-sh;observations.append(obs);differences.append(difference);top.plot([0,1],obs,'-o',color='#9fcde4',lw=1.5,ms=4);bottom.plot([0,1],difference,'-o',color='#b5b5b5',lw=1.4,ms=4,mfc='white');p_rows.append([session.split('-')[-1]]+[f"{float(x['shift_p_one_sided']):.3f}" for x in pair])
            q=[next(x for x in rat if x['rat']==animal and x['period']==t and x['denominator_region']==region and x['half_window_ms']=='50') for t in ('pre','post')];obs=np.array([float(x['observed_fraction']) for x in q])*100;sh=np.array([float(x['shift_mean_fraction']) for x in q])*100;dif=np.array([float(x['excess_fraction']) for x in q])*100;assert np.allclose(np.mean(observations,axis=0),obs) and np.allclose(np.mean(differences,axis=0),dif) and np.allclose(obs-sh,dif);audits.append({'rat':animal,'denominator':region,'session_shift_p':p_rows,'across_rat_p':paired_p})
            top.plot([0,1],obs,'-o',color='#005aaf',lw=2.8,ms=7);top.plot([0,1],sh,'--s',color='#c7520d',lw=2.8,ms=6);top.set_ylim(bottom=0);top.set_title(animal+' | '+region+' denominator',fontsize=12,fontweight='bold');top.set_ylabel('Co-occurrence (%)')
            bottom.axhline(0,color='#888',lw=1,ls=':');bottom.plot([0,1],dif,'-D',color='#222',lw=2.8,ms=6);bottom.set_ylabel('Observed − shift mean\n(percentage points)');bottom.set_title(f'Across rats, paired Pre/Post p = {paired_p:.3f} (n={nrat})',fontsize=9)
            for ax in (top,bottom):ax.set_xlim(-.15,1.15);ax.set_xticks([0,1],['Pre','Post']);ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False)
            table=tax.table(cellText=p_rows,colLabels=['Session','Pre p','Post p'],cellLoc='center',colLoc='center',loc='center');table.auto_set_font_size(False);table.set_fontsize(9);table.scale(.9,1.1);tax.set_title('Session p: observed > shift (one-sided, uncorrected)',fontsize=9,pad=1)
    fig.suptitle(args.method+' | NREM peak co-occurrence within ±50 ms',fontsize=16,fontweight='bold');fig.legend(handles=[Line2D([0],[0],color='#9fcde4',marker='o',label='Session observed'),Line2D([0],[0],color='#005aaf',marker='o',lw=2.8,label='Rat observed mean'),Line2D([0],[0],color='#c7520d',marker='s',ls='--',lw=2.8,label='Rat shift mean'),Line2D([0],[0],color='#b5b5b5',marker='o',mfc='white',label='Session difference'),Line2D([0],[0],color='#222',marker='D',lw=2.8,label='Rat mean difference')],loc='outside lower center',ncol=3,frameon=False)
    args.output.mkdir(parents=True);fig.savefig(args.output/'peak_cooccurrence_with_excess_and_p.png',dpi=170,facecolor='white');plt.close(fig);sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();(args.output/'provenance.json').write_text(json.dumps({'inputs_sha256':{str(x):sha(x) for x in files+[Path(__file__)]},'method':args.method,'window_half_ms':50,'session_p':'one-sided uncorrected, observed versus circular shifts','paired_p':'two-sided exact sign flip on rat-level pre/post differences of excess; independent symmetric rat effects; n=3','plot_checks':audits},indent=2)+'\n');print('Saved plot and verified group averages and displayed p values.')
if __name__=='__main__':main()
