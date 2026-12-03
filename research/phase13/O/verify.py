from accelerated import *
from observe import N,Q,P,Observer,decode
from chart import Chart,choose_multiplier
from random import Random
from time import perf_counter
from pathlib import Path
import json,sys
from collections import Counter

rng=Random(1315)
def save(name,rec):
    Path(name+'.json').write_text(json.dumps(rec,indent=2)+'\n');print(name,rec,flush=True)
def core():
    start=perf_counter();counts=Counter()
    for d in (1,2,4,8,12):
        jobs=[];answers=[]
        for i in range(40):
            n=rng.randrange(50);a=rng.randrange(-300,301);b=rng.randrange(-300,301);m=rng.randrange(1,90);cut=rng.randrange(m+1);mode=i%2
            jobs.append((mode,n,a,b,m,cut))
            answers.append([sum(x**j*((a*x+b)//m if mode else int((a*x+b)%m<cut)) for x in range(n))%65537 for j in range(d)])
        assert batch_floor(65537,d,jobs)==answers;counts['brute_floor_and_restricted_cases']+=len(jobs)
    for d in (2,4,8,12):
        jobs=[];answers=[]
        for i in range(5):
            n=rng.randrange(1,90);a=rng.randrange(-N,N);b=rng.randrange(-N,N);m=rng.randrange(N//2,N);cut=rng.randrange(m+1);mode=i%2
            jobs.append((mode,n,a,b,m,cut))
            answers.append(floor_weighted(n,a,b,m,d,P) if mode else restricted_powers(n,a,b,m,cut,d,P))
        assert batch_floor(P,d,jobs)==answers;counts['large_modulus_floor_reference_cases']+=len(jobs)
    for n,q in ((170,16),(330,16),(2690,128)):
        for k in (1,2,4):
            a=Deterministic(n,q,k,65537);b=Accelerated(n,q,k,65537)
            for i in (0,n-1,b.address(b.h*b.tail),rng.randrange(n)):
                assert a.psi(i)==b.psi(i);counts['targeted_dual_equivalences']+=1
            i=rng.randrange(n);a.update_raw(i,3);b.update_raw(i,3);assert a.snapshot()==b.snapshot();counts['individual_raw_equivalences']+=1
            b.update_raw(i,-3);assert not any(b.snapshot());counts['undo_cases']+=1
            # A complete stencil plus a separate raw update; batch detector must preserve all contributions.
            x=rng.randrange(n);raw=[((x+s)%n,7*v) for s,v in ((0,1),(b.A,-1),(b.B,-1),(b.A+b.B,1))]
            b.state=[0]*b.d;a.state=[0]*a.d
            for i,w in raw:a.update_raw(i,w)
            stats=b.update_raw_batch(raw);assert stats['recognized_stencils']==1 and stats['residual_raw_events']==0;assert a.snapshot()==b.snapshot();counts['stencil_batch_equivalences']+=1
            z=next(j for j in range(n) if j not in {i for i,_ in raw});a.update_raw(z,-2);b.state=[0]*b.d;stats=b.update_raw_batch(raw+[(z,-2)]);assert a.snapshot()==b.snapshot();assert stats['recognized_stencils']==1 and stats['residual_raw_events']==1;counts['mixed_batch_equivalences']+=1
            print('small',n,k,flush=True)
    save('core',dict(status='PASS',counts=dict(counts),elapsed_seconds=perf_counter()-start))
def single(i):
    now=perf_counter();b=Accelerated(k=4);setup=perf_counter()-now;a=Deterministic(k=4)
    now=perf_counter();a.update_raw(i,7);ref=perf_counter()-now
    now=perf_counter();b.update_raw(i,7);dt=perf_counter()-now
    assert a.snapshot()==b.snapshot()
    # undo from the same observed raw update, without retained event history
    b.update_raw(i,-7);assert not any(b.snapshot())
    save('single_'+str(i),dict(status='PASS',address=i,setup_seconds=setup,reference_seconds=ref,accelerated_seconds=dt,speedup=ref/dt,checks=2))
def full():
    now=perf_counter();b=Accelerated(k=4);setup=perf_counter()-now
    u,_,_,_=choose_multiplier();ch=Chart(N,Q,4,u,0);x=(N-1)*pow(u,-1,N)%N;assert not ch.safe(x)
    raw=[((x+s)%N,7*v) for s,v in ((0,1),(b.A,-1),(b.B,-1),(b.A+b.B,1))]
    want={(x-Q)%N:7,(x+1-Q)%N:-7,x:-7,(x+1)%N:7}
    # Generic path, no stencil recognition or access to expected coefficient descriptor.
    ts=perf_counter();times=[]
    for i,w in raw:
        st=perf_counter();b.update_raw(i,w);times.append(perf_counter()-st)
    generic=perf_counter()-ts;state=b.snapshot();b.state=[0]*b.d
    # Separate batch API uses only raw events and detects stencil if present.
    ts=perf_counter();stats=b.update_raw_batch(raw);batch=perf_counter()-ts;assert b.snapshot()==state and stats['recognized_stencils']==1
    ref=Deterministic(k=4)
    for i,w in want.items():ref.update(i,w)
    assert b.snapshot()==ref.snapshot()
    blob=b''.join(v.to_bytes(160,'big') for v in b.snapshot());b.state=[int.from_bytes(blob[j:j+160],'big') for j in range(0,len(blob),160)]
    ts=perf_counter();assert b.recover(100)==want;dec=perf_counter()-ts
    b.update_raw_batch([(i,-w) for i,w in raw]);assert not any(b.snapshot())
    base=Observer(k=4);ts=perf_counter()
    for i,w in raw:base.update_raw(i,w)
    baseupdate=perf_counter()-ts;ts=perf_counter();assert decode(N,Q,4,P,'geometric',base.snapshot(),100)==want;basedecode=perf_counter()-ts
    save('full',dict(status='PASS',setup_seconds=setup,generic_update_seconds=generic,generic_per_write_seconds=times,batch_update_seconds=batch,batch_stats=stats,decode_seconds=dec,baseline13k_update_seconds=baseupdate,baseline13k_decode_seconds=basedecode,packed_register_bytes=len(blob),public_table_residues=b.R*b.d,public_table_packed_bytes=160*b.R*b.d,checks=5))
if __name__=='__main__':
    arg=sys.argv[1];core() if arg=='core' else full() if arg=='full' else single(int(arg))
