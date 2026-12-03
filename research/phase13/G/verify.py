from residual import *
from spectral import certificate
from compression import kernel,center,delta
from math import lcm
from pathlib import Path
import random,time,json,statistics
rng=random.Random(1307); start=time.perf_counter();counts={}
certificate()
for _ in range(4000):
 n=rng.randrange(2,130);step=rng.randrange(-2*n,2*n+1);x=rng.randrange(-2*n,2*n+1);stride=rng.randrange(-2*n,2*n+1);k=rng.randrange(0,160)
 assert progression_H(n,step,x,stride,k)==sum((H(n,step,x-j*stride) for j in range(1,k+1)),Q(0))
counts['progression_sums']=4000
n,q,v,w,m,b=2690,128,8,16,16,2
s=Synth(n,q,v,m);r=Residual(n,q,w,m);assert kernel(n,w,m,b)==[-x for x in center(delta(0,5*b),b)]
f=[field(i,n,q,m) for i in range(n)];g=[field(i,n,w,m) for i in range(n)];target=g.copy();target[0]+=1
u=[s.top(i) for i in range(n)];den=lcm(*(x.denominator for x in u));u=[int(x*den) for x in u]
c=[sum(u[j]*target[(i-j)%n] for j in range(n)) for i in range(n)]
for i in range(n):
 assert r.difference(i)==Q(c[i]-c[(i-r.A)%n],den)
 assert r.local_check(i)
 assert r.dr(i)==target[i]-target[(i-1)%n]
 assert sum(c[j]*f[(i-j)%n] for j in range(n))==den*target[i]
counts.update(analog_difference_coordinates=n,analog_local_stencils=n,analog_residual_jumps=n,analog_reconstruction_coordinates=n)
assert sum(bool(x) for x in c)>=r.lower_bound()
results={}
for scale,alpha in ((512,Q(-1)),(1200,Q(1,M))):
 r=Residual(w=1<<scale,alpha=alpha);k=kernel(N,r.w,M,256);p=center(delta(0,1280),256)
 assert all(alpha*x==y for x,y in zip(k,p))
 points=[0,1,N-1,N//2,N//2+1,r.q,r.q+1]
 for _ in range(40):
  j=rng.randrange(1,r.l+1)
  for i in (j*r.w,1-j*r.w):points.extend([i,i-r.q,i+1,i-1])
 for _ in range(40):points.append(rng.randrange(N))
 for i in points:assert r.local_check(i)
 counts['full_stencil_scale_'+str(scale)]=len(points)
 for _ in range(12):
  i,a=rng.randrange(N),rng.randrange(N)
  assert r.difference(i,a)==r.difference(i-a)
 counts['full_translation_scale_'+str(scale)]=12
 ts=[];queries=[rng.randrange(N) for _ in range(12)]
 for _ in range(3):
  t=time.perf_counter();vals=[r.difference(i) for i in queries];ts.append((time.perf_counter()-t)/len(queries))
 results[str(scale)]={'secondary_coefficient':str(alpha),'jump_count':str(2*r.l+2),'top_jump_count':2*r.m,'top_support_lower_bound':str(r.lower_bound()),'top_support_upper_bound':str(N-1024),'median_seconds_per_difference':statistics.median(ts),'example_difference':str(vals[0])}
rec={'status':'PASS','N':str(N),'counts':counts,'total_verification_units':sum(counts.values()),'results':results,'elapsed_seconds':time.perf_counter()-start,'scope':'one secondary translate at target origin; gauge-invariant orbit differences only, not full coefficient oracle; no GPU experiment'}
Path(__file__).with_name('receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec,indent=2))
