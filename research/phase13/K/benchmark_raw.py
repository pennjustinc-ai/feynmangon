"""Repeat full-modulus raw polynomial moment timing (separate from verification)."""
from observe import *
from time import perf_counter
from statistics import median
import json
path=Path(__file__).with_name('receipt.json')
r=json.loads(path.read_text()); timings={}
for d in (7,31,95):
    ts=[]
    for _ in range(3):
        t=perf_counter();raw_moments(N,Q,N//3,d);ts.append(perf_counter()-t)
    timings[str(d+1)]={'median_seconds':median(ts),'trials_seconds':ts}
r['raw_moment_benchmarks']=timings
path.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(timings,indent=2))
