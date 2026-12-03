from observe import *
from random import Random
from time import perf_counter
from statistics import median
import json, platform, sys
r=Random(1311);counts=defaultdict(int);runs=[];start=perf_counter()
resume='--resume-final' in sys.argv
if resume:
 prev=json.loads(Path('checkpoint.json').read_text()); counts.update(prev['counts']); runs=prev['runs']; assert len(runs)==22
else:
 assert all(1279%d for d in range(2,36));x=4
 for _ in range(1277):x=(x*x-2)%P
 assert x==0 and N<P and N.bit_length()==1268
 counts['prime_certificate']=1
 assert N%2==0 and gcd(N,N//(2*Q)*Q)==1280 and gcd(N,1-(N//(2*Q)+1)*Q)==5
 for n in (5,12,19,31,170,330):
  for q in (1,2,4,8,16,32):
   for mod in (2,4,16,M):
    for a in (0,1,n-1,r.randrange(n)):
     want=[sum(field(n,q,a,i,mod)*i**j for i in range(n))%65537 for j in range(9)]
     assert raw_moments(n,q,a,8,p=65537,mod=mod)==want;counts['raw_moment_coordinate_checks']+=len(want)
 for s in (0,32,256,512,768,1024,1200,1236):
  q=1<<s;h=N//2;m,rem=divmod(h,q);blocks,last=divmod(m,M)
  sumwords=blocks*M*(M-1)//2+last*(last-1)//2
  expected=(2*(q*sumwords+(rem+1)*last)-last)%P
  for a in (0,N-1,r.randrange(N)):
   v=raw_moments(N,q,a,8);assert v[0]==expected;counts['full_raw_sum_checks']+=1
   z=raw_moments(N,q,N-1-a,8)
   assert z==[sum(comb(j,t)*(N-1)**(j-t)*(-1)**t*v[t] for t in range(j+1))%P for j in range(9)]
   counts['full_raw_reflection_coordinates']+=9
 for a in (0,1,N-1,r.randrange(N)):
  o=Observer(k=2);o.update(a,-7);vals=[0]*16
  for shift,sign in ((0,1),(1,-1),(Q,-1),(Q+1,1)):
   v=raw_moments(N,Q,(a+shift)%N,15)
   vals=[(x-7*sign*y)%P for x,y in zip(vals,v)]
  assert tuple(vals)==o.snapshot();counts['full_raw_to_filtered_coordinates']+=16
 for n in (170,330,490,650):
  q=16;L=n//gcd(n,n//(2*q)*q);lim=min(3,(L-1)//4)
  for k in range(lim+1):
   for trial in range(2):
    c={a:r.choice([-5,-1,1,7]) for a in r.sample(range(n),k)};o=Observer(n,q,k,p=65537);d=Observer(n,q,k,p=65537)
    for a,w in c.items():o.update(a,w)
    pts=list(range(n));r.shuffle(pts)
    for i in pts:d.update_raw(i,sum(w*field(n,q,a,i) for a,w in c.items()))
    assert d.snapshot()==o.snapshot();counts['dense_raw_stream_equivalence']+=1
    assert decode(n,q,k,65537,'geometric',d.snapshot(),100)==c;counts['dense_raw_stream_recovery']+=1
 for _ in range(2):
  a=r.randrange(N);w=r.choice([-3,5]);o=Observer(k=4);A=o.A;B=o.B
  for shift,sign in ((0,1),(A,-1),(B,-1),(A+B,1)):o.update_raw((a+shift)%N,w*sign)
  c={(a-Q)%N:w,(a+1-Q)%N:-w,a:-w,(a+1)%N:w}
  assert decode(N,Q,4,P,'geometric',o.snapshot(),100)==c;counts['full_raw_stencil_recovery']+=1
for k in (0,1,2,4,8,12):
 for trial in range(2):
  if resume and (k,trial)!=(12,1):continue
  if (k,trial)==(12,1):r=Random(131112)
  a=r.randrange(N);A=N//(2*Q)*Q;B=1-(N//(2*Q)+1)*Q
  locs=([r.randrange(N) for _ in range(k)] if trial==0 else [(a+x)%N for x in (0,A,B,A+B,1,2,3,4,5,6,7,8)][:k]);c={i:r.choice([-9,-1,1,7]) for i in locs}
  updates=list(c.items())+[(r.randrange(N),11) for _ in range(8)]
  updates+= [(i,-w) for i,w in updates[k:]];r.shuffle(updates)
  for mode in ('geometric','direct'):
   o=Observer(k=k,mode=mode);now=perf_counter()
   for i,w in updates:o.update(i,w)
   update_s=perf_counter()-now;snap=o.snapshot();assert set(vars(o))=={'n','q','k','p','mode','A','B','state'}
   for i,w in reversed(updates):o.update(i,-w)
   assert not any(o.snapshot());counts['exact_undo_checks']+=1
   payload=b''.join(x.to_bytes(160,'big') for x in snap);del o,snap
   state=tuple(int.from_bytes(payload[i:i+160],'big') for i in range(0,len(payload),160))
   now=perf_counter();got=decode(N,Q,k,P,mode,state,100);decode_s=perf_counter()-now
   assert got==c;counts['full_'+mode+'_recovery']+=1
   runs.append(dict(k=k,trial=trial,mode=mode,updates=len(updates),update_seconds=update_s,decode_seconds=decode_s,packed_bytes=len(payload),locator_degree=len(bm(state,P))-1))
   print('matched',k,trial,mode,round(decode_s,4),flush=True)
   Path('checkpoint.json').write_text(json.dumps(dict(counts=dict(counts),runs=runs)))
bench={}
for k in (0,1,2,4,8,12):
 bench[str(k)]={}
 for mode in ('geometric','direct'):
  z=[x for x in runs if x['k']==k and x['mode']==mode]
  bench[str(k)][mode]=dict(update_ms=median(x['update_seconds']*1000 for x in z),decode_ms=median(x['decode_seconds']*1000 for x in z),packed_bytes=z[0]['packed_bytes'],degrees=[x['locator_degree'] for x in z])
receipt=dict(status='PASS',N=str(N),modulus_bits=N.bit_length(),prime_bits=P.bit_length(),counts=dict(counts),total_verification_units=sum(counts.values()),benchmarks=bench,runs=runs,final_invocation_seconds=perf_counter()-start,resumed_after_timeout=resume,python=platform.python_version(),platform=platform.machine(),scope='CPU finite-field sketch, bounded integer coefficients; write-coupled observer only, no raw unknown-field acquisition guarantee; root solver includes subprocess launch; no GPU or physical-energy test')
Path(__file__).with_name('receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(bench,indent=2),flush=True)
