"""Independently check MATLAB checkpoints and CSV counts with NumPy and SciPy."""
import csv
import json
import os
import sys
import hashlib
from pathlib import Path

import numpy as np
from scipy.ndimage import label, find_objects
from scipy.io import loadmat
from scipy.signal import welch
from scipy.stats import t

def rows(path):
    """Read a CSV into dictionaries preserving session identifiers."""
    with path.open(encoding="utf-8-sig") as src:
        return list(csv.DictReader(src))

def equal(a, b):
    """Require agreement within rounding and serialization tolerances."""
    np.testing.assert_allclose(a, b, rtol=2e-8, atol=2e-8)

def clusters(mask, span):
    """Relabel an 8-connected image and select groups with both required spans."""
    marks, _ = label(mask, np.ones((3, 3)))
    return [marks == j for j, box in enumerate(find_objects(marks), 1)
            if all(s.stop-s.start >= extent for s, extent in zip(box, span))]

def check_row(folder, row, metrics):
    """Recompute one result from MATLAB arrays without MATLAB table decoding."""
    key = row['session'] + '_' + row['direction']
    method = int(row['method'])
    stem = folder / (key + '.mat')
    d = loadmat(stem, variable_names=['d'], simplify_cells=True)['d']
    assert stem.with_suffix('.png').stat().st_size > 5000
    if method < 3:
        if method == 1:
            a = d['traces']
            equal(a.mean(axis=1), 0)
            ci = np.percentile(a[1:], [2.5, 97.5], axis=0, method='hazen')
            equal(ci, d['ci'])
        else:
            erp = folder.parent / '01_erp' / stem.name
            a = loadmat(erp, variable_names=['d'], simplify_cells=True)['d']['traces']
            freq, a = welch(a, fs=1000, window=np.hamming(1250), noverlap=1188,
                            nfft=2048, detrend=False, axis=1)
            keep = (freq > 0) & (freq <= 200)
            equal(freq[keep], d['axis'])
            a = a[:, keep]
        assert len(a) == 1+int(row['surrogates'])
        equal(a[0], d['real'])
        equal(a[1:].mean(axis=0), d['null_mean'])
        z = (a[0]-a[1:].mean(axis=0))/a[1:].std(axis=0, ddof=1)
        equal(z, d['z'])
        points = ((a[0]<ci[0]) | (a[0]>ci[1])) if method == 1 else z >= 3
        equal(points.sum(), int(row['threshold_points']))
        scores = (a-a.mean(axis=0))/a.std(axis=0, ddof=1)
        maxima = (abs(scores) if method == 1 else scores).max(axis=1)
        p = np.mean(maxima >= maxima[0])
        prefix = 'erp' if method == 1 else 'spectrum'
        equal(p, float(metrics[prefix+'_max_p']))
        equal(p < .05, int(metrics[prefix+'_max']))
        n = 0
    elif method < 5:
        z = (d['real']-d['null_mean'])/d['null_sd']
        equal(z, d['z'])
        assert z.shape == (50, 375)
        positive = clusters(z >= 5, (2, 10))
        n = len(positive)+len(clusters(z <= -5, (2, 10)))
        f = d['frequency_hz']
        prefix = 'power_' if method == 3 else 'itpc_'
        for band, bounds in [('spw', (2,8)), ('ripple', (100,200))]:
            mask = ((f >= bounds[0]) & (f <= bounds[1]+1e-8))[:,None] & (abs(d['axis']) <= .1)
            equal(any(np.any(m & mask) for m in positive), int(metrics[prefix+band]))
            equal((d['real']-d['null_mean'])[mask].mean(), float(metrics[prefix+band+'_delta']))
        equal((np.abs(z) >= 5).sum(), int(row['threshold_points']))
    else:
        f = d['frequency_hz']
        valid = f[:, None] > 2*f[None, :]
        assert np.array_equal(valid, d['valid'])
        a = d['reps_z'].astype(float)
        equal(a.shape[1], int(row['blocks']))
        equal(d['mean_z'].T[valid.T], a.mean(axis=1))
        z = d['t']
        equal(z.T[valid.T], a.mean(axis=1)*np.sqrt(a.shape[1])/a.std(axis=1, ddof=1))
        masks = clusters(z > t.ppf(.9, a.shape[1]-1), (2, 2))
        null = d['null_max_mass']
        assert len(null) == 1000
        probs = []
        for mask in masks:
            idx = np.unique(d['labels'][mask])
            assert len(idx) == 1 and idx[0] > 0
            assert np.array_equal(mask, d['labels']==idx[0])
            probs.append((1+(null >= z[mask].sum()).sum())/(1+len(null)))
        equal(sorted(probs), np.sort(np.atleast_1d(d['p'])))
        equal(min(probs, default=np.nan), float(row['cluster_p']))
        n = sum(p < .05 for p in probs)
        roi = ((f >= 100) & (f <= 200+1e-8))[:,None] & ((f >= 2) & (f <= 8))
        equal(any(np.any(m & roi) and p < .05 for m,p in zip(masks,probs)), int(metrics['pac_roi']))
        equal(d['mean_z'][roi].mean(),float(metrics['pac_roi_z']))
    equal(n, int(row['reference_clusters']))
    score = z if method in (2, 5) else abs(z)
    ix = np.unravel_index(np.nanargmax(score), score.shape)
    equal(z[ix], float(row['peak_stat']))
    diff = d['mean_z'] if method == 5 else d['real']-d['null_mean']
    equal(diff[ix], float(row['effect']))
    if method in (1, 3, 4):
        equal(d['axis'][ix[-1]], float(row['peak_time_s']))
    if method > 1:
        equal(d['axis' if method == 2 else 'frequency_hz'][ix[0]], float(row['response_hz']))
    if method == 5:
        equal(d['frequency_hz'][ix[1]], float(row['phase_hz']))

def check_mapping(root):
    """Cross-reference date indices and selected shanks with source mappings."""
    info = Path(os.environ['HC14_INFO_ROOT'])
    project = Path(__file__).resolve().parents[3]
    index = Path(os.environ['HC14_ARCHIVE'])/'sessionindexing.mat'
    rat8 = project/'analysis/fig2c_batch/rat08_bla_shanks.csv'
    rat10 = info/'Rat10-Info/Structures/BLA.mat'
    rat11 = info/'Rat11-Info/Structures.txt'
    for path in [index, rat8, rat10, rat11]:
        print(path.name, hashlib.sha256(path.read_bytes()).hexdigest())
    mapping = loadmat(index, simplify_cells=True)
    lookup = {Path(path).name:tuple(pair) for path,pair in
              zip(mapping['xmlpath'],mapping['ratsessionindex'])}
    section = rat11.read_text().split('BLA')[1].split('CeCM')[0]
    pairs = {8: [(int(r['session']),int(r['shank'])) for r in rows(rat8)],
             10: loadmat(rat10)['BLA'],
             11: [tuple(map(int,line.split())) for line in section.splitlines() if line.strip()]}
    for row in rows(root/'screening.csv'):
        s = row['session']
        rat, ix = lookup.get(s,(int(row['rat'][3:]),None))
        assert rat == int(row['rat'][3:])
        shanks = [int(b) for a,b in pairs[rat] if a==ix]
        if not int(row['included']):
            assert not shanks and row['bla_shanks']=='unavailable'
            print(s, ix, 'BLA unavailable')
            continue
        assert sorted(shanks)==sorted(map(int,row['bla_shanks'].split(';'))), s
        for area in ['BLA','HPC']:
            p = json.loads((Path(row['event_root'])/s/(area+'_parameters.json')).read_text())
            assert p['session']==s and p['region']==area and p['detector']=='buzcode'
            assert p['channel_shank'] in list(map(int,row[area.lower()+'_shanks'].split(';')))
            assert p['passband_hz']==[100,300 if area=='BLA' else 200]
        print('PASS',s,'index',ix,'BLA shanks',shanks)

def check_paired_counts(root, info):
    """Check both-control intersections, QC flags and PAC peaks independently."""
    config = json.loads((root/'provenance.json').read_text())['config']
    qc = {x['session']:1-int(x['qc_pass']) for x in rows(Path(config['sleep_status']))}
    paired = rows(root/'bla_hpc_sessions.csv')
    assert len(paired) == config['expected_sessions']
    assert {x['session'] for x in paired} == {x['session'] for x in rows(root/'cohort.csv')}
    for r in paired:
        assert int(r['flagged']) == qc[r['session']]
    for group in rows(root/'bla_hpc_counts.csv'):
        key, scope = group['measure'], group['group']
        use = [r for r in paired if scope in ('all', r['rat'])
               or (scope == 'qc_pass' and not int(r['flagged']))]
        assert len(use) == int(group['total'])
        if key == 'pac_peak_roi':
            count = sum(2 <= float(r['pac_phase_hz']) <= 8 and
                        100 <= float(r['pac_amplitude_hz']) <= 200 for r in use)
            assert count == int(group['first'])
            continue
        hits = []
        for model, field in [('random','first'), ('shift','second')]:
            if key.startswith('pac') and model == 'shift':
                continue
            hits.append({r['session'] for r in use
                         if int(info[r['session'],'BLA_to_HPC',model][key])})
            assert len(hits[-1]) == int(group[field])
        if len(hits) == 2:
            assert hits[0] & hits[1] == {r['session'] for r in use if int(r[key+'_both'])}
            assert len(hits[0] & hits[1]) == int(group['both'])
    print('PASS BLA to HPC paired counts, PAC peak locations and sleep QC', flush=True)

def audit(root):
    """Check every direction, source hash, rat summary and per-method table."""
    check_mapping(root)
    info = {(r['session'], r['direction'], r['model']):r for r in rows(root/'metrics.csv')}
    assert len(info) == 4*len(rows(root/'cohort.csv'))
    if (root/'bla_hpc_counts.csv').exists():
        check_paired_counts(root, info)
    for group in rows(root/'counts.csv'):
        matches = [r for r in info.values() if r['direction']==group['direction']
                   and r['model']==group['model'] and (group['group'] in ('all', r['rat'])
                   or (group['group']=='qc_pass' and not int(r['flagged'])))]
        assert len(matches)==int(group['total'])
        assert sum(int(r[group['measure']]) for r in matches)==int(group['hits'])
    print('PASS counts, rat strata and flagged-session sensitivity analysis', flush=True)
    for batch in [root, root/'circular_shift']:
        print(batch.name, flush=True)
        files = rows(batch/'provenance_sha256.csv')
        for file in files:
            path = Path(file['path'])
            if path.suffix not in ('.m', '.cpp'):
                assert hashlib.sha256(path.read_bytes()).hexdigest() == file['sha256'], path
        data = rows(batch/'by_session.csv')
        assert len({(r['session'], r['method'], r['direction']) for r in data}) == len(data)
        assert len(data)==len(info)//2*(5 if batch==root else 4)
        for folder in sorted(batch.glob('0*_*')):
            r = rows(folder/'by_session.csv')
            assert len(r) == 2*len(rows(root/'cohort.csv'))
            for row in r:
                model = 'random' if batch == root else 'shift'
                check_row(folder, row, info[row['session'], row['direction'], model])
            print(f'PASS {folder.name} {len(r)} estimates, peaks and thresholds', flush=True)
        for group in rows(batch/'by_rat.csv'):
            rr = [r for r in data if all(group[k] == r[k] for k in ('rat','method','direction'))]
            field = 'threshold_points' if int(group['method']) < 3 else 'reference_clusters'
            equal(len(rr), int(group['usable_sessions']))
            equal(sum(int(r[field]) > 0 for r in rr), int(group['sessions_meeting_criterion']))
            equal(np.median([float(r['peak_stat']) for r in rr]), float(group['median_session_peak_stat']))
        print(f'PASS {len(data)} session-direction estimates and rat summaries', flush=True)

if __name__ == '__main__':
    audit(Path(sys.argv[1]))
