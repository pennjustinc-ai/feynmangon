from deterministic import *
from observe import Observer,decode
from chart import Chart,choose_multiplier
from time import perf_counter
from pathlib import Path
import json
# Four raw field writes deliberately at a chart boundary. Observer is not given c.
t=Deterministic(k=4);u,a,b,_=choose_multiplier();ch=Chart(N,Q,4,u,0);x=(N-1)*pow(u,-1,N)%N
raw=[((x+shift)%N,7*w) for shift,w in ((0,1),(t.A,-1),(t.B,-1),(t.A+t.B,1))]
expected={(x-Q)%N:7,(x+1-Q)%N:-7,x:-7,(x+1)%N:7};assert not ch.safe(x)
rows=[];start=perf_counter()
for i,w in raw:
    ts=perf_counter();t.update_raw(i,w);rows.append(perf_counter()-ts);print('raw write',len(rows),rows[-1],flush=True)
snapshot=t.snapshot();ref=Deterministic(k=4)
for i,w in expected.items():ref.update(i,w)
assert snapshot==ref.snapshot()
blob=b''.join(v.to_bytes(160,'big') for v in snapshot);other=Deterministic(k=4);other.state=[int.from_bytes(blob[i:i+160],'big') for i in range(0,len(blob),160)];ts=perf_counter();got=other.recover(100);dt=perf_counter()-ts;assert got==expected
# Matched prior observer, same raw writes (update plus decode).
baseline=Observer(k=4);ts=perf_counter()
for i,w in raw:baseline.update_raw(i,w)
bupd=perf_counter()-ts;ts=perf_counter();assert decode(N,Q,4,P,'geometric',baseline.snapshot(),100)==expected;bd=perf_counter()-ts
print('raw recovery',dt,bd,flush=True)
rec=dict(status='PASS',adversarial_old_cut=True,raw_updates=4,deterministic_register_bytes=len(blob),deterministic_update_seconds=sum(rows),deterministic_each_write_seconds=rows,deterministic_decode_seconds=dt,baseline_register_bytes=160*len(baseline.state),baseline_update_seconds=bupd,baseline_decode_seconds=bd,verification_units=3,elapsed_seconds=perf_counter()-start)
Path('raw.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec,flush=True)
