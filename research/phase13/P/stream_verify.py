"""Continuous four-event raw stream: full gate state, no host reset between events."""
from accelerated import Accelerated
from observe import N,P
from circuit import write,counts
from pathlib import Path
from time import perf_counter
import hashlib,json,subprocess
HERE=Path(__file__).resolve().parent
w=1279;k=4;rows=2*k
start=perf_counter();o=Accelerated(k=k);setup=perf_counter()-start
from chart import choose_multiplier
u,_,_,_=choose_multiplier();origin=(N-1)*pow(u,-1,N)%N;value=7;events=[((origin+shift)%N,value*sign) for shift,sign in ((0,1),(o.A,-1),(o.B,-1),(o.A+o.B,1))]
weights=[];times=[];state=[0]*rows
# Compute each event's unit dual weights independently, no stencil recognition or coefficient input.
for i,delta in events:
    o.state=[0]*rows;t=perf_counter();o.update_raw(i,1);times.append(perf_counter()-t);ws=list(o.snapshot());weights.append(ws);print("weight ready",len(weights),times[-1],flush=True)
    state=[(s+delta*v)%P for s,v in zip(state,ws)]
# Independent check from the known identity; this is not supplied to the gate execution.
expected={ (origin+shift)%N:value*sign for shift,sign in ((-o.q,1),(1-o.q,-1),(0,-1),(1,1))}
ref=Accelerated(k=k)
for a,v in expected.items():ref.update(a,v)
assert state==list(ref.snapshot())
print("weights verified",flush=True)
path=HERE/'add1279.txt';write(w,path)
inp=['stream',rows,len(events),*([0]*rows)]
for (_,delta),ws in zip(events,weights):inp.extend([delta%P,*ws])
t=perf_counter();out=subprocess.check_output([str(HERE/'runner'),str(path)],input=(' '.join(map(str,inp))+'\n').encode(),timeout=180).decode().split();wall=perf_counter()-t
print("gate stream executed",wall,flush=True)
assert out[:2]==['PASS','stream'];forward,roundtrip,bits,rails=map(int,out[2:6]);actual=list(map(int,out[8:]));assert actual==state
assert forward==len(events)*rows*w*(counts(w)['fredkin_gate_count']+6*w) and roundtrip==2*forward
assert bits==(rows+len(events)*(rows+1)+8)*w and rails==2*bits+2
# Decoder receives gate-produced state only, plus public geometry and budget.
ref.state=actual;t=perf_counter();got=ref.recover(bound=7);decode=perf_counter()-t;assert got==expected
hash_state=lambda xs:hashlib.sha256(b''.join(x.to_bytes(160,'little') for x in xs)).hexdigest()
receipt=dict(status='PASS',k=k,events=[{'address':str(i),'delta':v,'supplied_weights':list(map(str,ws))} for (i,v),ws in zip(events,weights)],forward_gates=forward,roundtrip_gates=roundtrip,logical_bits=bits,physical_rails=rails,measurement_bits=rows*w,preserved_operand_bits=len(events)*(rows+1)*w,shared_scratch_bits=8*w,setup_seconds=setup,weight_evaluation_seconds=times,forward_seconds=float(out[6]),inverse_seconds=float(out[7]),runner_wall_seconds=wall,decode_seconds=decode,measurement_initial_sha256=hash_state([0]*rows),measurement_forward_sha256=hash_state(actual),measurement_restored_sha256=hash_state([0]*rows),forward_residues=list(map(str,actual)),recovered={str(a):v for a,v in got.items()},elapsed_seconds=perf_counter()-start,scope='continuous gate-level accumulation, all inputs preserved, reverse restores all rails; host generates individual dual weights and decodes gate-produced measurement state; no stencil recognition in weight generation')
(HERE/'stream_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps({k:v for k,v in receipt.items() if k not in ('events','forward_residues','recovered')},indent=2))
