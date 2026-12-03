from fourier import *
from observe import Observer,decode,P
from random import Random
from time import perf_counter
from pathlib import Path
from collections import defaultdict
import json
rng=Random(1312);counts=defaultdict(int);runs=[];start=perf_counter()
for n in (170,330,490,650):
 for k in (1,2,3):
  if 2*k-1>=n//gcd(n,(n//32)*16):continue
  o=SpectralObserver(n,16,k,variation=10**7)
  for j in range(2*k):
   v=iv.mpc(0)
   for i in range(n):v+=field(n,16,0,i)*o._z(i*j)
   d=v-o._eigen(j);assert d.real.a<=0<=d.real.b and d.imag.a<=0<=d.imag.b
   counts['small_eigenvalue_enclosures']+=1
  c={i:rng.choice([-5,-2,1,7]) for i in rng.sample(range(n),k)}
  raw=SpectralObserver(n,16,k,variation=10**7);direct=SpectralObserver(n,16,k,variation=10**7)
  for a,w in c.items():direct.update(a,w,False)
  for i in range(n):raw.update(i,sum(w*field(n,16,a,i) for a,w in c.items()))
  assert raw.decode(*raw.snapshot())==direct.decode(*direct.snapshot())==c
  counts['small_raw_stream_recovery']+=1
  for x,y in zip(raw.centered(raw.state),direct.centered(direct.state)):
   assert max(abs(x[0]-y[0]),abs(x[1]-y[1]))<=raw.V+direct.V;counts['small_register_equivalence']+=1
print('small',dict(counts),flush=True)
for tr in range(2):
 a=rng.randrange(N);w=rng.choice([-3,5]);o=SpectralObserver(k=4);A=o.A;B=o.B
 c={(a-Q)%N:w,(a+1-Q)%N:-w,a:-w,(a+1)%N:w}
 events=[((a+z)%N,w*sign) for z,sign in ((0,1),(A,-1),(B,-1),(A+B,1))]
 old=Observer(k=4);t=perf_counter()
 for i,v in events:o.update(i,v)
 update=perf_counter()-t;t=perf_counter()
 try:got=o.decode(*o.snapshot());ok=got==c;assert ok
 except ValueError:ok=False
 sec=perf_counter()-t;assert o.check(c,*o.snapshot());counts['full_raw_stencil_candidate_certificates']+=1
 counts['full_raw_stencil_decoder_success' if ok else 'full_raw_stencil_decoder_failure']+=1
 t=perf_counter();assert o.decode_stencil(*o.snapshot())==c;fallback=perf_counter()-t;counts['full_raw_stencil_specialized_recovery']+=1
 for i,v in events:old.update_raw(i,v)
 t=perf_counter();assert decode(N,Q,4,P,'geometric',old.snapshot(),100)==c;oldsec=perf_counter()-t
 counts['full_raw_stencil_phase13K_control']+=1
 for i,v in reversed(events):o.update(i,-v)
 assert not any(x or y for x,y in o.state);counts['exact_register_undo']+=1
 runs.append(dict(type='raw_stencil',trial=tr,k=4,spectral_decoder_success=ok,specialized_decode_s=fallback,update_s=update,decode_s=sec,phase13K_decode_s=oldsec,fraction_bits=o.bits,register_bits=o.width,packed_bytes=(4*o.k*o.width+7)//8))
 print('stencil',tr,ok,sec,flush=True)
for k in (1,2,4):
 for tr in range(2 if k<=4 else 1):
  a=rng.randrange(N);locs=([a,(a+1)%N] if k==2 and tr==1 else [rng.randrange(N) for _ in range(k)])
  c={i:rng.choice([-7,-1,1,9]) for i in locs};t=perf_counter();o=SpectralObserver(k=k);setup=perf_counter()-t
  old=Observer(k=k,mode='direct');events=list(c.items());i=rng.randrange(N);events.extend([(i,11),(i,-11)]);rng.shuffle(events)
  t=perf_counter()
  for i,v in events:o.update(i,v,False)
  update=perf_counter()-t;t=perf_counter()
  for i,v in events:old.update(i,v)
  base_update=perf_counter()-t;state,V=o.snapshot();width=(o.width+7)//8
  payload=b''.join(v.to_bytes(width,'big') for pair in state for v in pair);read=[int.from_bytes(payload[i:i+width],'big') for i in range(0,len(payload),width)];snap=tuple(zip(read[::2],read[1::2]));assert snap==state
  t=perf_counter();got=o.decode(snap,V);dec=perf_counter()-t;assert got==c;counts['full_structured_spectral_recovery']+=1
  t=perf_counter();assert decode(N,Q,k,P,'direct',old.snapshot(),100)==c;basedec=perf_counter()-t;counts['full_conventional_control']+=1
  if k==2 and tr==1:counts['adjacent_full_width_recovery']+=1
  for i,v in reversed(events):o.update(i,-v,False)
  assert not any(x or y for x,y in o.state);counts['exact_register_undo']+=1
  runs.append(dict(type='structured',trial=tr,k=k,setup_s=setup,update_s=update,decode_s=dec,baseline_update_s=base_update,baseline_decode_s=basedec,fraction_bits=o.bits,register_bits=o.width,byte_aligned_payload=len(payload),packed_bytes=(4*k*o.width+7)//8,phase13K_geometric_bytes=8*k*160,phase13K_direct_bytes=2*k*160))
  print('structured',k,tr,round(setup,4),round(update,4),round(dec,4),flush=True)
  Path('checkpoint.json').write_text(json.dumps(dict(counts=counts,runs=runs),indent=2)+'\n')
L=N//1280;assert (-256*L)%P!=0;counts['nullspace_first_moment_obstruction']=1
r=dict(status='PASS_WITH_LIMITATION' if counts.get('full_raw_stencil_decoder_failure') else 'PASS',counts=dict(counts),runs=runs,total_verification_units=sum(v for k,v in counts.items() if not k.endswith('failure')),elapsed_seconds=perf_counter()-start,prior_attempt='Initial k=8 verification timed out; excluded from final rerun and no k=8 performance claim.',scope='Numerical candidate solver + interval-checked fixed-point candidate certificates. Failed candidates counted separately. Synthetic monitored updates only. No hardware experiment.')
Path('receipt.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items() if k!='runs'},indent=2))
