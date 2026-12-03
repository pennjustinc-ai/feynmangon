from collections import defaultdict
from random import Random
from time import perf_counter
from statistics import median
from pathlib import Path
import json
from moments import *
from recovery import recover as recover_regional
from optimal import Top,clean,eval_sparse_field
from phase1 import N
from spectral import certificate
rng=Random(1310);t=Top();counts=defaultdict(int);runs=[];start=perf_counter();certificate()
# Generic polynomial root recovery, including zero, close and congruent roots.
for n in (31,1000,2**80+7):
    for trial in range(30):
        xs=sorted(rng.sample(range(n),trial%10)) if n<2**63 else sorted({rng.randrange(n) for _ in range(trial%10)})
        ms=[sum(x**j for x in xs) for j in range(len(xs)+1)]
        got,_=integer_roots(newton(ms),n);assert got==xs;counts['generic_root_sets']+=1
bad=list(__import__('itertools').islice(primes(),12));step=1
for p in bad:step*=p
xs=[0,step,2*step,3*step];ms=[sum(x**j for x in xs) for j in range(5)]
got,stress=integer_roots(newton(ms),N);assert got==xs and stress['primes_tested']>=13;counts['adversarial_prime_collision']+=1
for n in (170,180,330,340,490,500,650,660):
    top=Top(n,16,128)
    for k in range(min(5,(top.L-1)//4)+1):
        for tr in range(2):
            c=clean([(i,Q(rng.choice([-7,-1,1,3]),rng.choice([1,2,5]))) for i in rng.sample(range(n),k)],n)
            d=DenseMomentObserver(top,c);o=MomentObserver(top,c)
            assert d.h==o.h;counts['dense_filter_crosschecks']+=1
            for name,fn in [('integer',lambda:recover_support(top,d.point,d.support_moment,k)),('modular',lambda:recover_modular(top,d.point,lambda:d.support_moment(0),d.modular_moment,k)),('signed',lambda:recover_signed(top,d.signed_moment,k))]:
                got,stats=fn();assert got==c;counts['small_'+name+'_recovery']+=1
            for i in range(n):assert eval_sparse_field(top,got,i)==d.point(i);counts['small_reconstructed_coordinates']+=1
for k in (0,1,2,4,8,12):
    for tr in range(5):
        a=rng.randrange(N)
        locs=([rng.randrange(N) for _ in range(k)] if tr in (0,1) else [a,(a+t.A)%N,(a+t.B)%N,(a+t.A+t.B)%N,0,N-1]+[rng.randrange(N) for _ in range(k)] if tr==2 else [(a+i)%N for i in range(k)] if tr==3 else [(a+i*step)%N for i in range(k)])
        c=clean([(i,Q(rng.choice([-7,-2,1,3]),rng.choice([1,2,5]))) for i in locs[:k]],N)
        ts=perf_counter();o=MomentObserver(t,c);setup=perf_counter()-ts
        funcs={'regional':lambda:recover_regional(t,o.point,o.energy,k),'integer':lambda:recover_support(t,o.point,o.support_moment,k),'modular':lambda:recover_modular(t,o.point,lambda:o.support_moment(0),o.modular_moment,k)}
        if k<=2:funcs['signed']=lambda:recover_signed(t,o.signed_moment,k)
        names=list(funcs);rng.shuffle(names)
        for name in names:
            now=perf_counter();got,stats=funcs[name]();dt=perf_counter()-now
            assert got==c;counts['full_'+name+'_recovery']+=1
            runs.append(dict(method=name,k=k,trial=tr,seconds=dt,setup_seconds=setup,**stats))
# Linear measurement identity, independent dense direct sum of raw y.
for n in (170,330,490):
    top=Top(n,16,128);d=DenseMomentObserver(top,{0:Q(2,3),n-1:Q(-4,7)})
    for j in range(8):
        raw=sum((d.point(i)*(i**j-((i+1)%n)**j-((i+top.q)%n)**j+((i+top.q+1)%n)**j) for i in range(n)),Q(0))
        assert raw==d.signed_moment(j);counts['raw_linear_moment_identity']+=1
# Signed moment generic cancellation (zero root and zero leading moment).
for xs,ws in [([0,3],[1,-1]),([0,1,2],[1,-2,1]),([0],[7]),([],[])]:
    seq=[sum((Q(w)*x**j for x,w in zip(xs,ws)),Q(0)) for j in range(2*len(xs)+2)]
    a=bm(seq);assert all(v.denominator==1 for v in a);got,_=integer_roots([int(v) for v in a],10);assert got==xs;counts['signed_cancellation_cases']+=1
for fn in [lambda:recover_support(t,lambda x:0,lambda j:5,1),lambda:recover_modular(t,lambda x:0,lambda:5,lambda j,M:0,1),lambda:recover_signed(t,lambda j:0,(t.L+3)//4)]:
    try:fn();raise AssertionError('must reject')
    except ValueError:counts['rejection_checks']+=1
bench={}
for k in (0,1,2,4,8,12):
    bench[str(k)]={}
    for name in ('regional','integer','modular','signed'):
        rr=[r for r in runs if r['k']==k and r['method']==name]
        if not rr:continue
        b=dict(trials=len(rr),median_seconds=median(r['seconds'] for r in rr),median_setup_seconds=median(r['setup_seconds'] for r in rr))
        for key in ('energy_queries','original_point_queries','moment_queries','point_queries','moment_payload_bits','primes_tested','support'):
            if key in rr[0]:b['median_'+key]=median(r[key] for r in rr);b['max_'+key]=max(r[key] for r in rr)
        bench[str(k)][name]=b
receipt=dict(status='PASS',N=str(N),address_bits=N.bit_length(),counts=dict(counts),total_verification_units=sum(counts.values()),prime_stress=stress,benchmarks=bench,full_width_runs=runs,elapsed_seconds=perf_counter()-start,scope='Exact promised top-scale recovery. Synthetic descriptor observers; timings include moment computation and reconstruction but exclude setup. Payload excludes point values, request metadata, and transport framing; modular fixed widths, integer actual unsigned widths. No raw acquisition, noise, GPU or physical advantage.')
Path(__file__).with_name('receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps({key:v for key,v in receipt.items() if key not in ('N','full_width_runs')},indent=2))
