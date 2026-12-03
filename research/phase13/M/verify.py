import json,random,statistics,time,subprocess
from pathlib import Path
from collections import Counter
from chart import *
from observe import field,decode,add_atom,bm
rng=random.Random(1313);counts=Counter();runs=[];start=time.perf_counter()
# Lucas-Lehmer certificate for inherited prime.
assert all(1279%d for d in range(2,36));v=4
for _ in range(1277):v=(v*v-2)%P
assert v==0;counts['prime_certificate']+=1
now=time.perf_counter();u,a,b,it=choose_multiplier();setup=time.perf_counter()-now
W=abs(a)+abs(b); assert gcd(u,N)==1 and 10**186*W<N and 10**187*W>N
counts['full_width_lattice_certificate']+=1
# Independent explicit field on smaller cycles, exact safe/bad cut count.
for n,q in ((170,16),(330,16),(490,16),(650,16),(2690,128)):
    uu,aa,bb,_=choose_multiplier(n,q);ww=abs(aa)+abs(bb)
    for i in (0,1,n-1,rng.randrange(n)):
        assert sum(not Chart(n,q,1,uu,r,65537).safe(i) for r in range(n))==ww;counts['exhaustive_cut_counts']+=1
    for k in (1,2,4):
        for trial in range(3):
            ch=Chart(n,q,k,uu,rng.randrange(n),65537);c={i:rng.choice([-7,-1,1,5]) for i in rng.sample([i for i in range(n) if ch.safe(i)],k)}
            raw=Chart(n,q,k,uu,ch.offset,65537)
            for i,w in c.items():ch.update(i,w)
            for i in range(n):raw.update_raw(i,sum(w*field(n,q,x,i) for x,w in c.items()))
            assert ch.snapshot()==raw.snapshot();counts['dense_raw_register_equivalence']+=2*k
            want=[sum(w*pow(ch.x(i),j,65537) for i,w in c.items())%65537 for j in range(2*k)]
            assert ch.ordinary_moments()==want;counts['triangular_moment_checks']+=2*k
            assert raw.recover(100)==c;counts['small_dense_recoveries']+=1
# Full modulus, structured writes including cancellations, distinct, adjacent, stencil overlap.
for k in (0,1,2,4,8,12):
    for trial in range(3):
        x=rng.randrange(N);off=rng.randrange(N)
        locs=([rng.randrange(N) for _ in range(k)] if trial==0 else [(x+i)%N for i in range(k)] if trial==1 else [(x+i)%N for i in (0,N//(2*Q)*Q,1-(N//(2*Q)+1)*Q,1-Q,1,2,3,4,5,6,7,8)][:k])
        c={i:rng.choice([-9,-1,1,7]) for i in locs};ch=Chart(N,Q,k,u,off);direct=Observer(k=k,mode='direct')
        assert all(ch.safe(i) for i in c)
        updates=list(c.items());extra=[(rng.randrange(N),rng.choice([-11,13])) for _ in range(8)];updates+=extra+[(i,-w) for i,w in extra];rng.shuffle(updates)
        for mode,o in (('chart',ch),('direct',direct)):
            now=time.perf_counter()
            for i,w in updates:o.update(i,w)
            upd=time.perf_counter()-now;snap=o.snapshot();payload=b''.join(v.to_bytes(160,'big') for v in snap)
            for i,w in reversed(updates):o.update(i,-w)
            assert not any(o.snapshot());counts['exact_undo_checks']+=1
            state=[int.from_bytes(payload[i:i+160],'big') for i in range(0,len(payload),160)]
            if mode=='chart':
                new=Chart(N,Q,k,u,off);new.state=state;want=[sum(w*pow(new.x(i),j,P) for i,w in c.items())%P for j in range(2*k)]
                assert new.ordinary_moments()==want;counts['full_triangular_moment_checks']+=2*k
                now=time.perf_counter();got=new.recover(100);dt=time.perf_counter()-now
                degree=len(bm(new.ordinary_moments(),P))-1
            else:
                now=time.perf_counter();got=decode(N,Q,k,P,'direct',state,100);dt=time.perf_counter()-now;degree=len(bm(state,P))-1
            assert got==c;counts['full_'+mode+'_recoveries']+=1
            runs.append(dict(k=k,trial=trial,mode=mode,update_seconds=upd,decode_seconds=dt,packed_bytes=len(payload),locator_degree=degree,updates=len(updates)))
        print('matched',k,trial,flush=True)
# Genuine full-N raw sparse y, no coefficient descriptor passed to observer.
raw_runs=[]
for trial in range(3):
    x=rng.randrange(N);w=rng.choice([-7,3]);off=rng.randrange(N);ch=Chart(N,Q,4,u,off);base=Observer(k=4)
    c={(x-Q)%N:w,(x+1-Q)%N:-w,x:-w,(x+1)%N:w};assert all(ch.safe(i) for i in c)
    raw=[((x+s)%N,w*v) for s,v in ((0,1),(ch.A,-1),(ch.B,-1),(ch.A+ch.B,1))]
    for mode,o in (('chart',ch),('13K_geometric',base)):
        now=time.perf_counter()
        for i,w in raw:o.update_raw(i,w)
        upd=time.perf_counter()-now;now=time.perf_counter()
        got=o.recover(100) if mode=='chart' else decode(N,Q,4,P,'geometric',o.snapshot(),100)
        dt=time.perf_counter()-now;assert got==c;counts['full_raw_'+mode+'_recovery']+=1
        raw_runs.append(dict(trial=trial,mode=mode,update_seconds=upd,decode_seconds=dt,packed_bytes=160*len(o.state)))
# Force a boundary collision: the conditional moment inversion is not universal.
ch=Chart(N,Q,1,u,0);badx=0 if min(0,a)+min(0,b)<0 else N-1
ch=Chart(N,Q,1,u,badx);assert not ch.safe(0);ch.update(0,1)
assert ch.ordinary_moments()!=[1,badx];counts['forced_cut_counterexample']+=1
bad_outcome=''
try:got=ch.recover(100);bad_outcome='wrong_candidate' if got!={0:1} else 'unexpected_true';assert got!={0:1}
except (ValueError,AssertionError,subprocess.SubprocessError):bad_outcome='rejected'
# Deterministic majority version: disjoint bad arcs, at most k bad charts.
n,q,k=2690,128,3;uu,aa,bb,_=choose_multiplier(n,q);ww=abs(aa)+abs(bb);assert (2*k+1)*ww<=n
for trial in range(4):
    charts=[Chart(n,q,k,uu,(trial*31+j*ww)%n,65537) for j in range(2*k+1)]
    badsets=[{i for i in range(n) if not c.safe(i)} for c in charts];assert sum(map(len,badsets))==len(set.union(*badsets));counts['disjoint_cut_certificates']+=1
    c={rng.choice(sorted(badsets[j])):rng.choice([-3,7]) for j in range(k)}
    for ch in charts:
        for i,w in c.items():ch.update(i,w)
    assert majority_decode(charts,100)==c;counts['deterministic_majority_recoveries']+=1
bench={}
for k in (0,1,2,4,8,12):
    bench[str(k)]={}
    for mode in ('chart','direct'):
        rr=[r for r in runs if r['mode']==mode and r['k']==k];bench[str(k)][mode]=dict(decode_ms=statistics.median(r['decode_seconds']*1000 for r in rr),update_ms=statistics.median(r['update_seconds']*1000 for r in rr),packed_bytes=rr[0]['packed_bytes'],degrees=[r['locator_degree'] for r in rr])
rawbench={m:dict(decode_ms=statistics.median(r['decode_seconds']*1000 for r in raw_runs if r['mode']==m),update_ms=statistics.median(r['update_seconds']*1000 for r in raw_runs if r['mode']==m),packed_bytes=next(r['packed_bytes'] for r in raw_runs if r['mode']==m)) for m in ('chart','13K_geometric')}
rec=dict(status='PASS_CONDITIONAL',N=str(N),prime_bits=P.bit_length(),multiplier=str(u),alpha=str(a),beta=str(b),bad_width=str(W),bad_fraction=float(Fraction(W,N)),k12_union_bound=float(Fraction(12*W,N)),lll_iterations=it,setup_seconds=setup,counts=dict(counts),total_verification_units=sum(counts.values()),benchmarks=bench,raw_benchmark=rawbench,runs=runs,raw_runs=raw_runs,bad_chart_outcome=bad_outcome,elapsed_seconds=time.perf_counter()-start,scope='exact field residues; conditional no-wrap theorem, random uniform offset bound for fixed independent support; synthetic CPU updates; no hardware or retrospective raw field initialization; inherited root solver capped retries')
Path('receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps({k:v for k,v in rec.items() if k not in ('runs','raw_runs','N','multiplier','alpha','beta','bad_width')},indent=2))
