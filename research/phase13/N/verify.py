from deterministic import *
from observe import field,Observer,decode,ev,bm
from chart import Chart,choose_multiplier
from time import perf_counter
from random import Random
from collections import Counter
from pathlib import Path
import json,statistics,sys
rng=Random(1314); counts=Counter(); runs=[];start=perf_counter()
# Reproducible signed floor tests, including modulus=1 and empty ranges.
for _ in range(1000):
    n=rng.randrange(70);a=rng.randrange(-200,201);b=rng.randrange(-200,201);m=rng.randrange(1,80);cut=rng.randrange(m+1);d=rng.randrange(1,9);p=65537
    assert floor_weighted(n,a,b,m,d,p)==[sum(i**j*((a*i+b)//m) for i in range(n))%p for j in range(d)]
    assert restricted_powers(n,a,b,m,cut,d,p)==[sum(i**j for i in range(n) if (a*i+b)%m<cut)%p for j in range(d)]
    counts['weighted_floor_cases']+=1;counts['restricted_power_cases']+=1
for _ in range(30):
    n=rng.randrange(200);a=rng.randrange(-N,N);b=rng.randrange(-N,N);m=rng.randrange(N//2,N);cut=rng.randrange(m+1);d=rng.randrange(1,9)
    assert fast_restricted(n,a,b,m,cut,d,P)==restricted_powers(n,a,b,m,cut,d,P);counts['accelerator_reference_cases']+=1
# Independent explicit small-cycle dual weights: every stencil location and all rows.
for n,q in ((170,16),(330,16),(490,16),(650,16),(2690,128)):
    for k in (1,2,4):
        t=Deterministic(n,q,k,65537);ps=[t.psi(i) for i in range(n)]
        for i in range(n):
            a,b,c,e=[ps[(i+x)%n] for x in (0,t.A,t.B,t.A+t.B)];r,z,v=t.coords(i);x=r*t.K+t.h*z+v
            assert [(a[j]-b[j]-c[j]+e[j])%t.p for j in range(t.d)]==[t.weight(z)*pow(x,j,t.p)%t.p for j in range(t.d)]
            counts['small_dual_coordinates']+=1
            assert t.address(x)==i and t.weight(z)%t.p;counts['address_weight_coordinates']+=1
        for tr in range(3):
            c={i:rng.choice([-9,-3,1,7]) for i in rng.sample(range(n),k)};raw=[sum(w*field(n,q,i,z) for i,w in c.items()) for z in range(n)]
            t.state=[0]*t.d
            for i,w in c.items():t.update(i,w)
            expect=t.snapshot();u=Deterministic(n,q,k,65537)
            # Direct independent summation over explicit y and its four shifted dual weights.
            for i,w in enumerate(raw):
                for sh,sign in ((-q,1),(1-q,-1),(0,-1),(1,1)):
                    for j,v in enumerate(ps[(i+sh)%n]):u.state[j]=(u.state[j]+w*sign*v)%u.p
            assert u.snapshot()==expect and u.recover(100)==c;counts['small_dense_raw_recoveries']+=1
            # Actual raw update API against cached reference, then undo.
            i=rng.randrange(n);w=rng.randrange(-20,21);s=u.snapshot();u.update_raw(i,w)
            assert u.snapshot()==tuple((s[j]+w*(ps[(i-q)%n][j]-ps[(i+1-q)%n][j]-ps[i][j]+ps[(i+1)%n][j]))%u.p for j in range(u.d))
            u.update_raw(i,-w);assert u.snapshot()==s;counts['raw_undo_cases']+=1
    print('small verified',n,flush=True)
# Full-width address bijection, all block phases and tail edges. Actual 13M bad cut.
u,a,b,_=choose_multiplier();inv=pow(u,-1,N);W=abs(a)+abs(b)
assert all(1279%d for d in range(2,36));v=4
for _ in range(1277):v=(v*v-2)%P
assert v==0;counts['prime_certificate']+=1
for k in (1,2,4,8,12):
    t=Deterministic(k=k);chart=Chart(N,Q,k,u,0);direct=Observer(k=k,mode='direct')
    for i in (0,1,N-1,*[t.address(r*t.K+t.h*z+c) for r in (0,t.g-1) for z in (0,t.R-1,t.tail,t.L-1) for c in (0,t.h-1)]):
        r,z,c=t.coords(i);assert t.address(r*t.K+t.h*z+c)==i and t.weight(z)%P;counts['full_address_weight_cases']+=1
    for trial in range(3):
        if trial==0:
            # Every selected address is unsafe in the old chart.
            xs=[(N-1-j) if a>0 and b>0 else (-min(0,a)-min(0,b)-1-j)%N for j in range(k)]
            loc=[x*inv%N for x in xs];assert all(not chart.safe(i) for i in loc);counts['adversarial_cut_trials']+=1
        elif trial==1:loc=[(N-1-j)%N for j in range(k)]
        else:loc=rng.sample(range(100000),k);loc=[t.address(t.h*(t.tail+(i%t.tail_len))+(i%t.h)) for i in loc];loc=list(dict.fromkeys(loc))
        c={i:rng.choice([-9,-3,1,7]) for i in loc};extra=[(rng.randrange(N),3),(rng.randrange(N),-2)];updates=list(c.items())+extra+[(i,-v) for i,v in extra];rng.shuffle(updates)
        for mode,o in (('deterministic',t),('direct',direct)):
            o.state=[0]*len(o.state);ts=perf_counter()
            for i,v in updates:o.update(i,v)
            update=perf_counter()-ts;payload=b''.join(v.to_bytes(160,'big') for v in o.snapshot())
            for i,v in reversed(updates):o.update(i,-v)
            assert not any(o.snapshot());counts['full_exact_undo_cases']+=1
            state=[int.from_bytes(payload[j:j+160],'big') for j in range(0,len(payload),160)];ts=perf_counter()
            if mode=='deterministic':
                o.state=state;got=o.recover(100)
            else:got=decode(N,Q,k,P,'direct',state,100)
            dt=perf_counter()-ts;assert got==c;counts['full_'+mode+'_recovery_cases']+=1
            runs.append(dict(mode=mode,k=k,trial=trial,actual_support=len(c),update_seconds=update,decode_seconds=dt,packed_bytes=len(payload),degree=len(bm(state,P))-1))
        print('matched',k,trial,flush=True)
# Full-width dual tests at arbitrary coordinates and at weight-block boundaries.
for k in (1,2):
    t=Deterministic(k=k)
    for i in (0,N-1,t.address(t.h*t.tail),rng.randrange(N)):
        a,b,c,e=[t.psi(i+x) for x in (0,t.A,t.B,t.A+t.B)];r,z,v=t.coords(i);x=r*t.K+t.h*z+v
        assert [(a[j]-b[j]-c[j]+e[j])%P for j in range(t.d)]==[t.weight(z)*pow(x,j,P)%P for j in range(t.d)];counts['full_dual_cases']+=1
rec=dict(status='PASS_CORE',counts=dict(counts),runs=runs,elapsed_seconds=perf_counter()-start,scope='exact cut-free 2k linear measurement theorem; roots solver retry cap; tests use CPU, no physical/gate advantage')
Path('core.json').write_text(json.dumps(rec,indent=2)+'\n');print('core complete',dict(counts),flush=True)
