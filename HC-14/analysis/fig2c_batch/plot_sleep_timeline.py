#!/usr/bin/env python3
"""Plot existing Buzcode states; no state detection or spike computation.

Usage: python plot_sleep_timeline.py --run RESULT_DIRECTORY [--output NEW_DIRECTORY]
Requires matplotlib. Intervals use the input [start_s, end_s) boundaries.
"""
import argparse
import csv
import json
import math
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch

COLORS = {'Wake': '#b9bec4', 'NREM': '#337bb8', 'REM': '#df7950', 'Unclassified': '#eee8c9'}
NAMES = {'0': 'Unclassified', '1': 'Wake', '3': 'NREM', '5': 'REM'}


def load_session(path):
    with path.open(newline='') as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f'Empty state file: {path}')
    blocks = []
    for row in rows:
        start, end = float(row['start_s']), float(row['end_s'])
        state = NAMES[row['buz_state']]
        if not math.isclose(end-start, 1, abs_tol=1e-6):
            raise ValueError(f'Expected one-second bins: {path}')
        if blocks and not math.isclose(start, blocks[-1]['end_s'], abs_tol=1e-6):
            raise ValueError(f'Noncontiguous input at {start} in {path}')
        if blocks and blocks[-1]['state'] == state:
            blocks[-1]['end_s'] = end
        else:
            blocks.append({'state': state, 'start_s': start, 'end_s': end})
    counters = {'NREM': 0, 'REM': 0}
    for block in blocks:
        block['duration_s'] = block['end_s'] - block['start_s']
        if block['state'] in counters:
            counters[block['state']] += 1
            block['episode_id'] = f"{block['state']}-{counters[block['state']]:03d}"
        else:
            block['episode_id'] = ''
    return blocks


def hms(value):
    whole = int(value)
    return f'{whole//3600:02d}:{(whole%3600)//60:02d}:{whole%60:02d}'


def draw_bar(ax, blocks, lo, hi):
    for b in blocks:
        a, z = max(lo, b['start_s']), min(hi, b['end_s'])
        if z > a:
            ax.barh(0, z-a, left=a, height=.35, color=COLORS[b['state']], linewidth=0)
    ax.set_xlim(lo, hi)
    ax.set_ylim(-.35, 1.2)
    ax.set_yticks([])
    for side in ('left', 'right', 'top'):
        ax.spines[side].set_visible(False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run', required=True, type=Path, help='existing run with sessions/*/states_1s.csv')
    p.add_argument('--output', type=Path, help='new output directory')
    p.add_argument('--window-minutes', type=float, default=10, help='detail row width in minutes')
    a = p.parse_args()
    if a.window_minutes <= 0:
        p.error('--window-minutes must be positive')
    root = Path(__file__).resolve().parents[2]
    output = a.output or root/'result'/('sleep_timeline_' + datetime.now().strftime('%Y%m%d_%H%M%S'))
    paths = sorted((a.run/'sessions').glob('*/states_1s.csv'))
    if not paths:
        p.error('No sessions/*/states_1s.csv found')
    sessions = [(f.parent.name, load_session(f)) for f in paths]
    output.mkdir(parents=True, exist_ok=False)
    columns = ['session', 'episode_id', 'state', 'start_s', 'end_s', 'duration_s']
    with (output/'sleep_episodes.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        for name, blocks in sessions:
            for b in blocks:
                if b['state'] in ('NREM', 'REM'):
                    writer.writerow({'session': name, **b})
    legend = [Patch(facecolor=c, label=n) for n, c in COLORS.items()]
    fig, axes = plt.subplots(len(sessions), 1, figsize=(16, 1.18*len(sessions)+2.5), sharex=True, layout='constrained')
    axes = list(axes) if len(sessions) > 1 else [axes]
    duration = max(b[-1]['end_s'] for _, b in sessions)
    for ax, (name, blocks) in zip(axes, sessions):
        draw_bar(ax, blocks, 0, duration)
        ax.set_ylim(-.35, .35)
        ax.set_ylabel(name, rotation=0, ha='right', va='center', fontsize=9, labelpad=8)
    axes[-1].set_xlabel('Time since recording start (hours)')
    ticks = list(range(0, math.ceil(duration/3600)*3600+1, 3600))
    axes[-1].set_xticks(ticks, [f'{t/3600:g}' for t in ticks])
    axes[-1].set_xlim(0, duration)
    rats = ' + '.join(sorted({name.split('-')[0] for name, _ in sessions}))
    fig.suptitle(f'{rats}: automatic candidate sleep states', fontsize=15)
    fig.legend(handles=legend, loc='outside upper right', ncols=4, frameon=False)
    fig.savefig(output/'sleep_states_overview.png', dpi=180)
    fig.savefig(output/'sleep_states_overview.pdf')
    plt.close(fig)
    # One page per session: rows show successive 10-minute windows. Each bout's
    # complete duration is written at its first visible point, even if it spans rows.
    with PdfPages(output/'sleep_states_detail.pdf') as pdf:
        for name, blocks in sessions:
            step = a.window_minutes * 60
            end = blocks[-1]['end_s']
            nrows = math.ceil(end/step)
            fig, axes = plt.subplots(nrows, 1, figsize=(16, max(5, nrows*.72+2.2)), squeeze=False)
            for i, ax in enumerate(axes[:, 0]):
                lo, hi = i*step, min((i+1)*step, end)
                draw_bar(ax, blocks, lo, hi)
                for b in blocks:
                    if b['episode_id'] and lo <= b['start_s'] < hi:
                        ax.text(b['start_s'], .22, f"{b['duration_s']:.0f}s", rotation=90,
                                ha='center', va='bottom', fontsize=5, color=COLORS[b['state']], clip_on=True)
                ax.set_xticks([lo, hi], [hms(lo), hms(hi)], fontsize=6)
                ax.tick_params(axis='x', length=2, pad=1)
            fig.suptitle(f'{name}: episode durations (seconds) · recording-relative time', fontsize=13)
            fig.legend(handles=legend, loc='upper right', ncols=4, frameon=False, fontsize=8)
            fig.subplots_adjust(left=.06, right=.98, top=.96, bottom=.025, hspace=.48)
            pdf.savefig(fig)
            plt.close(fig)
    metadata = {'source_run': str(a.run.resolve()), 'sessions': [n for n, _ in sessions],
                'detail_window_minutes': a.window_minutes, 'time_definition': 'recording-relative seconds; half-open [start,end)',
                'note': 'Unvalidated automatic candidate states; durations reflect entire contiguous bouts, even across detail rows.'}
    (output/'provenance.json').write_text(json.dumps(metadata, indent=2)+'\n')
    print(f'Created {output}: {len(sessions)} sessions, {sum(bool(b["episode_id"]) for _,bs in sessions for b in bs)} REM/NREM episodes')


if __name__ == '__main__':
    main()
