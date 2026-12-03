from optimal import *
from spectral import certificate
from math import lcm
from random import Random
from pathlib import Path
import json,time,statistics
rng=Random(1308);start=time.perf_counter();counts=defaultdict(int)
certificate()
for n in (170,180,330,340,490,500,650,660):
    t=Top(n,16,128);f=[field(i,n,16,128) for i in range(n)]
    can=[t.dipole(i) for i in range(n)];opt=[t.optimal_dipole(i) for i in range(n)];den=lcm(*(x.denominator for x in can+opt));c=[int(v*den) for v in can];o=[int(v*den) for v in opt]
    assert sum(bool(v) for v in o)==t.dipole_minimum();counts['exact_analogue_support_counts']+=1
    for r in range(t.d):
        v=can[r::t.d]
        if r%5 in (0,1,4):assert len(set(v))==t.L
        else:assert not any(v)
        assert len(set((opt[i]-can[i]) for i in range(r,n,t.d)))==1
        counts['residue_injectivity_and_gauge']+=1
    for r in range(t.b):assert sum(opt[i]-can[i] for i in range(r,t.d,t.b))==0;counts['gauge_zero_sum']+=1
    for i in range(n):
        want=den*(int(i==0)-int(i==t.A))
        assert sum(c[j]*f[(i-j)%n] for j in range(n))==want
        assert sum(o[j]*f[(i-j)%n] for j in range(n))==want
        assert t.sparse_coeff(i,[(0,1),(t.A,-1)])==can[i]-sum(can[i%t.d::t.d],Q(0))/t.L
        counts['ungauged_reconstruction_coordinates']+=1;counts['optimal_reconstruction_coordinates']+=1;counts['absolute_oracle_coordinates']+=1
    for _ in range(3):
        a=rng.randrange(n);v=rng.randrange(1,10);target,coeff=t.stencil([(a,v)])
        assert len(coeff)==4 and len(coeff)<t.L
        for i in range(n):assert eval_sparse_field(t,coeff,i)==target.get(i,0);counts['small_stencil_coordinates']+=1
    # Independently check arbitrary admissible sparse target (five-residue balanced).
    a=rng.randrange(t.b);edits=[(a+j*t.b,1) for j in range(5)]
    vals=[t.sparse_coeff(i,edits) for i in range(n)];dd=lcm(*(x.denominator for x in vals));v=[int(x*dd) for x in vals];target=clean(edits,n)
    for i in range(n):assert sum(v[j]*f[(i-j)%n] for j in range(n))==dd*target.get(i,0);counts['balanced_target_reconstruction_coordinates']+=1
    assert not t.admissible([(0,1)])
    # Exhaust finite gauge patterns with one +/-1 pair in a group. Min nonzero null weight.
    for r in range(t.b):
        for j in range(5):
            for k in range(j+1,5):
                g={i: (int(i%t.d==r+j*t.b)-int(i%t.d==r+k*t.b)) for i in range(n)}
                assert sum(bool(v) for v in g.values())==2*t.L
                # All translates annihilate this nullspace vector; check representative coordinate.
                assert sum(g[i]*f[-i%n] for i in range(n))==0;counts['nullspace_weight_examples']+=1

t=Top();assert t.admissible([(0,1),(t.A,-1)]) and not t.admissible([(0,1)])
for r in range(t.b):
    i0=5*(r*pow(5,-1,t.b)%t.b)
    anchors=[i0,i0-t.q,i0+t.q]
    assert sum(t.dipole(i) for i in anchors)==0
    assert all(t.optimal_dipole(i)==0 for i in anchors)
    counts['full_width_gauge_groups']+=1
for _ in range(120):
    a=rng.randrange(N);i=rng.randrange(N);x=(i-a)%N
    edits=[(a,1),((a+t.A)%N,-1)]
    assert t.dipole(i,a)-t.sparse_coeff(i,edits)==t.dipole(i+t.d,a)-t.sparse_coeff(i+t.d,edits)
    assert t.optimal_dipole(i,a)-t.dipole(i,a)==t.optimal_dipole(i+t.d,a)-t.dipole(i+t.d,a)
    assert t.optimal_dipole(i,a)==t.optimal_dipole(x)
    counts['full_width_oracle_and_gauge_trials']+=1
# Test structured multi-seed stencil on full modulus, with samples at discontinuities and exact target locations.
for _ in range(25):
    seeds=[(rng.randrange(N),rng.choice([-2,-1,1,2])) for j in range(3)]
    target,coeff=t.stencil(seeds);assert len(coeff)<=12 and len(coeff)<t.L
    pts=set(target)|set(coeff)|{rng.randrange(N) for j in range(20)}
    for a in coeff:
        for j in (1,t.m,rng.randrange(1,t.m+1)):
            for k in (a+j*t.q,a+1-j*t.q):pts.update((k-1,k,k+1))
    for i in pts:assert eval_sparse_field(t,coeff,i)==target.get(i%N,0);counts['full_width_stencil_samples']+=1
queries=[rng.randrange(N) for _ in range(40)];times=[]
for fn in (t.dipole,t.optimal_dipole,lambda i:t.sparse_coeff(i,[(0,1),(t.A,-1)])):
    ts=[]
    for _ in range(3):
        now=time.perf_counter();vals=[fn(i) for i in queries];ts.append((time.perf_counter()-now)/len(queries))
    times.append(statistics.median(ts))
receipt={'status':'PASS','N':str(N),'b':t.b,'d':t.d,'A':str(t.A),'B':str(t.B),'orbit_repetitions':str(t.L),'minimum_nonzero_nullspace_support':str(2*t.L),'unique_sparse_top_threshold_inclusive':str(t.L-1),'optimal_dipole_top_support':str(t.dipole_minimum()),'four_point_stencil_top_support':4,'counts':dict(counts),'total_verification_units':sum(counts.values()),'benchmark':dict(zip(('ungauged_dipole_seconds','optimal_dipole_seconds','generic_sparse_target_seconds'),times)),'benchmark_batches':3,'queries_per_batch':40,'elapsed_seconds':time.perf_counter()-start,'scope':'top-only synthesis; exact proof for full N, explicit smaller reconstructions; no full-width vector enumeration or GPU test'}
Path(__file__).with_name('receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))
