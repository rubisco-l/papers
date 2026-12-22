"""Independently verify paired results, then draw the two figures."""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy.stats import rankdata, false_discovery_control

OUT = Path(sys.argv[1])
RATS = {'Rat08': ('#2469ac', 'o'), 'Rat10': ('#dc7026', '^'), 'Rat11': ('#008669', 's')}
LABELS = {'rate_min': 'Rate (events/min)', 'duration_ms': 'Duration (ms)',
          'power_sd': 'Peak power (SD)', 'amplitude_uv': 'Peak-to-peak (µV)',
          'peak_hz': '1/f-corrected peak (Hz)', 'cycles': 'Complete cycles',
          'bandwidth_hz': 'Bandwidth (Hz)', 'entropy': 'Spectral entropy'}
STAGES = ['NREM', 'REM', 'RUN']


def rows(name):
    """Read a result CSV as a list of dictionaries."""
    with (OUT / (name + '.csv')).open() as stream:
        return list(csv.DictReader(stream))


def paired(data, metric):
    """Select finite region pairs and retain session identifiers."""
    xy = np.array([[float(r[k + metric]) for k in ['BLA_', 'HPC_']] for r in data])
    ok = np.isfinite(xy).all(axis=1)
    return xy[ok], np.array([r['session'] for r in data])[ok]


def verify_sources():
    """Check the seven unchanged metrics and reconstruct final RUN events."""
    import json
    config = json.loads((OUT/'provenance.json').read_text())['config']
    prev = OUT.parent/Path(config['previous']).name
    for stage in STAGES[:2]:
        with (prev/(stage+'.csv')).open() as f:
            prior={r['session']:r for r in csv.DictReader(f)}
        for r in rows(stage):
            for key, val in prior[r['session']].items():
                if key.endswith('peak_hz') or key in ['session','rat']:
                    continue
                assert np.isclose(float(r[key]),float(val)),(stage,r['session'],key)
    freq = rows('frequency_qc')
    assert len(freq)==6*len(rows('RUN'))
    for a in freq:
        assert 0 < int(a['peak_n']) <= int(a['spec_n']) <= int(a['events'])
        assert np.isclose(float(a['valid_fraction']),int(a['peak_n'])/int(a['spec_n']))
        assert config['search'][0]<=float(a['peak_hz'])<=config['search'][1]
    for a in rows('RUN'):
        for region in ['BLA','HPC']:
            prefix='run_detection/'+a['session']+'/'+region
            params=json.loads((OUT/(prefix+'_parameters.json')).read_text())
            start,end = params['intervals']
            assert np.isclose((end-start)/3600,float(a['hours']))
            masks=rows(prefix+'_artifact_intervals')
            candidates=rows(prefix+'_epoch_candidates')
            final=rows(prefix+'_epoch_events')
            keep=[]
            for e in candidates:
                x,y=float(e['start_s']),float(e['stop_s'])
                assert start<=x<=float(e['peak_s'])<=y<=end
                reject=any(x<float(b['stop_s']) and y>float(b['start_s']) for b in masks)
                assert reject==(e.pop('artifact_overlap') in ('1','true'))
                if not reject:
                    keep.append(e)
            assert keep==final and len(final)==int(a[region+'_events'])
    print('PASS: sleep metrics, peak QC and RUN boundaries, masks and event lists')


def verify():
    """Check paired differences, exact signed ranks, effect sizes and BH."""
    for stage in STAGES:
        data = rows(stage)
        assert len(set(r['session'] for r in data)) == len(data)
        for r in data:
            for k in ['BLA_', 'HPC_']:
                n = int(r[k+'events'])
                assert np.isclose(float(r[k+'rate_min']), n / (60*float(r['hours'])))
                assert 0 < int(r[k+'wave_n']) <= n
                assert 0 <= int(r[k+'line_n']) <= int(r[k+'spec_n']) <= n
    for sample in ['all', 'exclude_flag']:
        tests = [r for r in rows('statistics') if r['sample'] == sample]
        assert len(tests) == 24
        for r in tests:
            data = [a for a in rows(r['stage']) if sample == 'all' or a['qc_flag'] in ('0','false')]
            xy, _ = paired(data, r['metric'])
            d = np.round(xy[:,0] - xy[:,1], 10)
            assert int(r['pairs']) == len(d) and np.isclose(np.median(d), float(r['median_delta']))
            d = d[d != 0]
            assert len(d) == int(r['nonzero'])
            # Dynamic programming over doubled ranks preserves tied half-ranks.
            ranks = np.rint(2*rankdata(abs(d))).astype(int)
            counts = np.array([1], dtype=np.int64)
            for v in ranks:
                counts = np.pad(counts, (0,v)) + np.pad(counts, (v,0))
            diff = int(ranks @ np.sign(d))
            tail = abs(2*np.arange(len(counts)) - ranks.sum()) >= abs(diff)
            p = counts[tail].sum()/counts.sum()
            assert np.isclose(p, float(r['p']), atol=1e-12, rtol=1e-10), (r,p)
            if len(d):
                assert np.isclose(diff/ranks.sum(), float(r['rank_biserial']))
        q = false_discovery_control([float(r['p']) for r in tests])
        assert np.allclose(q,[float(r['q']) for r in tests],atol=1e-12)
    print('PASS: paired data, 48 exact signed-rank tests, effect sizes and two BH families')


def draw(number, title, metrics):
    """Draw region pairs by stage with deterministic session offsets."""
    ink = '#172e43'
    plt.rcParams.update({'font.size':11, 'text.color':ink, 'axes.labelcolor':ink,
                         'xtick.color':ink, 'ytick.color':ink, 'pdf.fonttype':42})
    fig, axes = plt.subplots(4,3,figsize=(14.6,13.4),sharey='row')
    fig.subplots_adjust(left=.079,right=.97,top=.866,bottom=.089,hspace=.47,wspace=.15)
    fig.text(.055,.962,f'FIG. {number}    /    BLA  +  HPC',color='#527081',weight='bold',fontsize=11)
    fig.text(.055,.928,title,fontsize=21,weight='bold')
    handles = [Line2D([],[],color=c,marker=m,ls='',label=k,ms=7) for k,(c,m) in RATS.items()]
    fig.legend(handles=handles,ncol=3,loc='upper right',bbox_to_anchor=(.98,.972),
               frameon=False,handletextpad=.15,columnspacing=1.1)
    tests = {(r['stage'],r['metric']): r for r in rows('statistics') if r['sample']=='all'}
    for j,stage in enumerate(STAGES):
        data = rows(stage)
        fig.text([.214,.525,.835][j],.894,stage,ha='center',weight='bold',fontsize=15)
        for i,key in enumerate(metrics):
            ax = axes[i,j]
            xy, ids = paired(data,key)
            r = tests[stage,key]
            p,q = float(r['p']),float(r['q'])
            stars = '*'*sum(q < x for x in (.05,.01,.001))
            ax.text(0,1.06,chr(65+3*i+j),transform=ax.transAxes,weight='bold',fontsize=13)
            ax.text(.52,1.06,f'p = {p:.3g}    q = {q:.3g}   {stars}',ha='center',
                    transform=ax.transAxes,fontsize=10.5,weight='bold' if stars else 'normal')
            boxes = []
            for region,values in zip(['BLA','HPC'],xy.T):
                q1,med,q3 = [float(r[region+'_'+stat]) for stat in ['q1','median','q3']]
                extent = 1.5*(q3-q1)
                boxes.append(dict(q1=q1,med=med,q3=q3,whislo=min(q1,min(values[values>=q1-extent])),
                                  whishi=max(q3,max(values[values<=q3+extent]))))
            ax.bxp(boxes,positions=[0,1],widths=.42,showfliers=False,patch_artist=True,
                       boxprops=dict(facecolor='#e6edf2',edgecolor='#687e90'),
                       medianprops=dict(color=ink,lw=2.2),whiskerprops=dict(color='#687e90'),
                       capprops=dict(color='#687e90'),zorder=1)
            for k,(pair,session) in enumerate(zip(xy,ids)):
                color,mark = RATS[session[:5]]
                shift = .34*(((k*7)%18)/17-.5)
                xx = np.array([0,1])+shift
                ax.plot(xx,pair,color=color,lw=.92,alpha=.50,zorder=2)
                ax.scatter(xx,pair,color=color,marker=mark,s=33,edgecolor='white',lw=.55,zorder=3)
            ax.set_xticks([0,1],['BLA','HPC'])
            ax.set_xlim(-.42,1.42)
            ax.margins(y=.11)
            if not j:
                ax.set_ylabel(LABELS[key],labelpad=10)
            ax.spines[['right','top','left']].set_visible(False)
            ax.spines['bottom'].set_color('#bbc9d3')
            ax.set_axisbelow(True)
            ax.grid(axis='y',color='#dce6ed',lw=.7)
            ax.tick_params(length=0,pad=5)
            ax.yaxis.set_major_locator(plt.MaxNLocator(5))
    n = len(rows('NREM'))
    fig.text(.055,.043,f'{n} paired sessions from 3 rats   /   Each line links one session. Boxes show median and IQR, whiskers 1.5 × IQR.',fontsize=10)
    fig.text(.055,.023,'Two-sided Wilcoxon signed-rank, unadjusted for rat clustering. BH across 24 tests.   * q < .05   ** q < .01   *** q < .001',fontsize=9.6)
    for ext in ['png','pdf']:
        fig.savefig(OUT/f'Fig{number}.{ext}',dpi=220)
    plt.close(fig)


if __name__ == '__main__':
    verify_sources()
    verify()
    draw(1,'Basic ripple characteristics',list(LABELS)[:4])
    draw(2,'Spectral and oscillatory characteristics',list(LABELS)[4:])
