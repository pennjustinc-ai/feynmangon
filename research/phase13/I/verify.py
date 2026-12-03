from recovery import *
from optimal import Top
from phase1 import N
from quantized import arc,dp
from spectral import certificate
from random import Random
from pathlib import Path
from time import perf_counter
import json,statistics
rng=Random(1309);counts=defaultdict(int);start=perf_counter();certificate()
for n in (31,60,101,170,330):
    for _ in range(100):
        step=rng.randrange(-n+1,n);L=n//gcd(n,step);k=min(5,(L-1)//2)
        c=clean([(rng.randrange(n),Q(rng.randint(-9,9),rng.randint(1,9))) for j in range(k)],n)
        assert integrate(n,step,shift_filter(c.items(),n,(step,)),k)==c;counts['generic_integration_trials']+=1
for n in (170,180,330,340,490,500,650,660):
    t=Top(n,16,128);lim=min(8,(t.L-1)//4)
    for k in range(lim+1):
        for trial in range(3):
            c=clean([(i,Q(rng.choice([-7,-1,1,3]),rng.choice([1,2,5]))) for i in rng.sample(range(n),k)],n)
            dense=DenseObserver(t,c);fast=SparseObserver(t,c)
            for _ in range(12):
                a,b=sorted((rng.randrange(n+1),rng.randrange(n+1)))
                assert fast.energy(a,b)==dense.energy(a,b);counts['small_energy_checks']+=1
            got,stats=recover(t,dense.point,dense.energy,k);assert got==c;counts['small_dense_recovery_trials']+=1
            for i in range(n):assert eval_sparse_field(t,got,i)==dense.point(i);counts['small_recovered_field_coordinates']+=1
t=Top();runs=[]
for k in (0,1,2,4,8,12):
    for trial in range(6):
        a=rng.randrange(N)
        locs=([a,(a+t.A)%N,(a+t.B)%N,(a+t.A+t.B)%N,0,N-1]+[rng.randrange(N) for _ in range(k)]) if trial%2 else [rng.randrange(N) for _ in range(k)]
        if trial==5:locs=[(a+i)%N for i in range(k)]
        c=clean([(i,Q(rng.choice([-7,-2,1,3]),rng.choice([1,2,5]))) for i in locs[:k]],N)
        obs=SparseObserver(t,c);now=perf_counter();got,stats=recover(t,obs.point,obs.energy,k);dt=perf_counter()-now
        assert got==c;counts['full_width_recovery_trials']+=1;runs.append(dict(k=k,trial=trial,seconds=dt,**stats))
        for i in list(c)+[rng.randrange(N) for _ in range(8)]:
            assert eval_sparse_field(t,got,i)==obs.point(i);counts['full_width_recovered_field_samples']+=1
for n,q,M,c in [(330,16,128,{0:Q(2),329:Q(-3,2)}),(N,1<<1236,1<<32,{N-1:Q(3,2)})]:
    top=Top(n,q,M);obs=SparseObserver(top,c);s=q.bit_length()-1;bits=M.bit_length()-1
    def corr(l,r,a,b):return sum(w*v*arc(n,l,r-l,(i+a)%n,(j+b)%n,s,s,bits,bits,method=dp) for i,w in c.items() for j,v in c.items())
    for l,r in [(0,n),(0,n//3),(n-2,n)]:
        assert energy_from_correlations(top,l,r,corr)==obs.energy(l,r);counts['independent_correlation_energy_checks']+=1
small=Top(330,16,128)
for a in range(small.n):
    target,c=small.stencil([(a,1)]);assert len(target)==len(c)==4
    for i in target:assert eval_sparse_field(small,c,i)==target[i]
    counts['point_lower_bound_witnesses']+=1
for fn in [lambda:recover(t,lambda i:0,lambda l,r:0,(t.L+3)//4),lambda:locate(5,lambda l,r:1,lambda i:0,1),lambda:integrate(11,1,{0:Q(1)},2)]:
    try:fn();raise AssertionError('must reject')
    except ValueError:counts['rejection_checks']+=1
bench={}
for k in (0,1,2,4,8,12):
    rr=[r for r in runs if r['k']==k];bench[str(k)]=dict(median_seconds=statistics.median(r['seconds'] for r in rr),median_energy_queries=statistics.median(r['energy_queries'] for r in rr),max_energy_queries=max(r['energy_queries'] for r in rr),max_original_point_queries=max(r['original_point_queries'] for r in rr))
receipt=dict(status='PASS',N=str(N),address_bits=N.bit_length(),counts=dict(counts),total_verification_units=sum(counts.values()),full_width_trials=runs,benchmarks=bench,point_only_lower_bound=str((N+3)//4),recovery_k_upper_inclusive=str((t.L-1)//4),elapsed_seconds=perf_counter()-start,scope='Promised top-scale sparse recovery with exact filtered regional energy access; synthetic observer timings exclude setup; no GPU or physical advantage.')
Path(__file__).with_name('receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps({k:v for k,v in receipt.items() if k not in ('full_width_trials','N','point_only_lower_bound','recovery_k_upper_inclusive')},indent=2))
