#!/usr/bin/env python3
"""Render descriptive report and figure from MATLAB co-ripple summaries."""
import csv, sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def read(path):
    with path.open(newline='') as f: return list(csv.DictReader(f))
root=Path(sys.argv[1]); rows=read(root/'shift/summary.csv'); sessions=list(dict.fromkeys(x['session'] for x in rows)); lines=['# 九个 session：HPC–BLA co-ripple','', '事件来源为 unified_nine_sessions_20261130_01，使用整段排伪迹 epoch 基线。下表是严格 >25 ms 一对一配对、同一连续无掩码睡眠状态片段的 NREM 结果。有效时长已扣除两脑区掩码并集；pre/post 依主 run 前后分类。每组用 999 次同状态压缩时间循环时移 BLA，p 为单侧未校正经验 p。','','| Session | Pre 配对数 / 小时 | Pre 随机均值 | Pre p | Post 配对数 / 小时 | Post 随机均值 | Post p |','|---|---:|---:|---:|---:|---:|---:|']
pre=[];post=[]
for s in sessions:
    a,b=[next(x for x in rows if x['session']==s and x['period']==t and x['stage']=='NREM') for t in ('pre','post')];pre.append(float(a['pairs_per_hour']));post.append(float(b['pairs_per_hour']))
    def f(x):return f"{x['observed_pairs']} / {float(x['pairs_per_hour']):.2f} | {float(x['null_mean']):.2f} | {float(x['p_one_sided']):.3f}"
    lines.append(f'| {s} | {f(a)} | {f(b)} |')
lines+=['','该基线下全部 NREM pre/post 比较的单侧未校正 p 均大于 0.05；不等于证明没有耦合。REM 和总睡眠结果见 shift/summary.csv；事件总数、双向条件比例、15/25/35 ms 敏感性、峰值邻近分析及逐事件配对见 overlap/。', '', 'shift 与 overlap 的分析范围不同：前者仅保留完整处在同一无掩码状态片段的事件，后者按峰值状态分类，因此计数可能不同。随机时移依赖同状态压缩时间内的平稳性；BLA 事件局部起源和自动睡眠分期尚未验证。Rat11 BLA 组织学 session 索引根据数据清单日期顺序推断，尚需独立核实。九个 session 来自三只大鼠，不视为九个独立动物；pre/post 数值仅为描述。']
(root/'report.md').write_text('\n'.join(lines)+'\n')
x=np.arange(len(sessions));fig,ax=plt.subplots(figsize=(11,4.5));ax.bar(x-.2,pre,.4,label='Pre');ax.bar(x+.2,post,.4,label='Post');ax.set_xticks(x,sessions,rotation=45,ha='right');ax.set_ylabel('Pairs per clean NREM hour');ax.set_title('HPC–BLA overlap >25 ms');ax.legend(frameon=False);fig.tight_layout();fig.savefig(root/'pre_post_nrem.png',dpi=160);plt.close(fig)
