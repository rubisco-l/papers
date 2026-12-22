"""Independently check raw projections, matched PPI and all aggregate decisions."""
import csv
import os
from pathlib import Path
import numpy as np
from scipy.io import loadmat

root = Path(os.environ["PPI_OUT"])
work = root / "_work"
a = loadmat(work / "audit.mat")
x = a["signal"].ravel()
ind = a["test"].astype(int)-1
n = round(2000/2.75)
h = np.hanning(n+1)*np.exp(-4j*np.pi*np.arange(n+1)/n)
test = []
for i in ind.T:
    pre = np.angle(x[i[:, None]-50-n+np.arange(n+1)] @ h)
    post = np.angle(x[i[:, None]+50+np.arange(n+1)] @ h)
    b = np.floor((pre % (2*np.pi))*8/(2*np.pi)).astype(int)
    if not test:
        target = np.bincount(b)/len(i)
    test.append(abs(sum(target[j]*np.exp(1j*(post-pre)[b == j]).mean() for j in range(8))))
paths = sorted(work.glob("Rat*.mat"))
V = np.array([loadmat(f)["V"] for f in paths])
assert V.shape == (29, 2, 5, 10001)
np.testing.assert_allclose(test, V[0, 0, 1, [0, 1, 318, -1]], atol=1e-8)
print("PASS direct Hann projections and matched PPI, 4 columns")
with (root/"stats.csv").open() as f:
    rows = list(csv.DictReader(f))
with (Path(os.environ["HC14_GROUP_OUTPUT"])/"coverage.csv").open() as f:
    cov = list(csv.DictReader(f))
rat = np.array([r["rat"] for r in cov])
ok = np.array([r["flagged"]=="0" for r in cov])
assert [p.stem for p in paths] == [r["session"] for r in cov]
sets = list(V) + [V[rat == r].mean(0) for r in sorted(set(rat))]
for mask in [np.ones(29, bool), ok]:
    sets.append(np.mean([V[mask & (rat == r)].mean(0) for r in sorted(set(rat))], 0))
A = np.array(sets).reshape(-1, 10001)
p = (1+(A[:, 1:] <= A[:, :1]).sum(1))/10001
q = []
for group in [p[:290], *p[290:].reshape(-1, 10)]:
    order = np.argsort(group)
    adj = group[order]*len(group)/np.arange(1, len(group)+1)
    q.extend(np.minimum.accumulate(adj[::-1])[::-1][order.argsort()])
for key, ref in [('observed', A[:, 0]), ('matched', A[:, 1:].mean(1)), ('p', p), ('q', q)]:
    np.testing.assert_allclose([float(r[key]) for r in rows], ref, atol=1e-10)
print("PASS 340 observed, matched, lower-tail p, BH q")
