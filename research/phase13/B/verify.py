import json,random,time,statistics,platform
from pathlib import Path
from quantized import *
from correlation import correlation
r=random.Random(1302);checks={};rec={'phase':'13B','seed':1302,'checks':checks,'benchmarks':[]}
count=0
for A in range(-5,6):
 for B in range(-5,6):
  for j in range(4):
   for k in range(4):
    for m in (0,1,2,7,16,23):
     assert pair(m,A,j,B,k)==sum(((x+A)>>j&1)*((x+B)>>k&1) for x in range(m));count+=1
checks['bit_pair_cases']=count
for _ in range(600):
 m=r.randrange(60);u=r.randrange(-70,71);v=r.randrange(-70,71);e=r.choice([-1,1]);f=r.choice([-1,1]);s,t=r.randrange(7),r.randrange(7);b,c=r.randrange(1,6),r.randrange(1,6)
 want=sum(((u+e*x)>>s&((1<<b)-1))*((v+f*x)>>t&((1<<c)-1)) for x in range(m))
 assert affine(m,u,e,v,f,s,t,b,c)==dp(m,u,e,v,f,s,t,b,c)==want
checks['signed_affine_cases']=600
count=0
for n in range(3,13):
 for k in range(n):
  for st in range(n):
   for L in range(n+1):
    s,t=(st+k)%3,(L+k)%3;want=sum(word(n,st+i,0,s,3)*word(n,st+i,k,t,3) for i in range(L))
    assert arc(n,st,L,0,k,s,t,3,3)==arc(n,st,L,0,k,s,t,3,3,dp)==want;count+=1
checks['small_arcs_varied_scales']=count
for _ in range(300):
 n=r.randrange(3,120);a,b,st=[r.randrange(n) for j in range(3)];L=r.randrange(n+1);s,t=r.randrange(8),r.randrange(8);wa,wb=r.randrange(1,9),r.randrange(1,9)
 A={r.randrange(n):r.getrandbits(wa) for j in range(12)};B={r.randrange(n):r.getrandbits(wb) for j in range(12)};B[next(iter(A))]=r.getrandbits(wb)
 want=sum((word(n,i,a,s,wa)^A.get(i%n,0))*(word(n,i,b,t,wb)^B.get(i%n,0)) for i in range(st,st+L))
 assert corrected(n,st,L,a,b,s,t,A,B,wa,wb)==corrected(n,st,L,a,b,s,t,A,B,wa,wb,dp)==want
 x=r.getrandbits(n.bit_length()+wa+wb);assert reversible(n,st,L,a,b,s,t,A,B,reversible(n,st,L,a,b,s,t,A,B,x,wa,wb),wa,wb)==x
checks['small_sparse_roundtrips']=300
print('small passed',checks,flush=True)
a,b=N-123,N//3;st=N-51;matrix=[]
for s in SHIFTS:
 row=[]
 for t in SHIFTS:
  v=arc(N,st,N,a,b,s,t);assert v==arc(N,st,N,a,b,s,t,method=dp);row.append(str(v))
 matrix.append(row)
checks['full_scale_matrix']=64
print('64 full-width pairs passed',flush=True)
for _ in range(24):
 a,b,st=[r.randrange(N) for j in range(3)];L=r.randrange(N+1);cut=r.randrange(L+1);s,t=r.choice(SHIFTS),r.choice(SHIFTS)
 v=arc(N,st,L,a,b,s,t);assert v==arc(N,st,L,a,b,s,t,method=dp)==arc(N,st,cut,a,b,s,t)+arc(N,(st+cut)%N,L-cut,a,b,s,t);assert v==arc(N,st,L,b,a,t,s)
 A={st:r.getrandbits(32),a:r.getrandbits(32)};B={st:r.getrandbits(32),b:r.getrandbits(32)}
 assert corrected(N,st,L,a,b,s,t,A,B)==corrected(N,st,L,a,b,s,t,A,B,method=dp)
 x=r.getrandbits(N.bit_length()+64);assert reversible(N,st,L,a,b,s,t,A,B,reversible(N,st,L,a,b,s,t,A,B,x))==x
checks['full_random_arc_sparse_roundtrips']=24
for a,b in [(0,0),(0,N//2),(N-1,N//3)]:assert arc(N,0,N,a,b,0,0,N.bit_length(),N.bit_length(),dp)==correlation(N,a,b)
checks['unquantized_cubic_crosschecks']=3
print('full tests passed',flush=True)
for n in (1000,100000,N):
 pairs=[(r.randrange(n),r.randrange(n),r.randrange(n),n,s,t) for s,t in [(0,0),(0,32),(256,512),(1200,1236)]]
 if n!=N:pairs=[(a,b,st,L,0,0) for a,b,st,L,s,t in pairs]
 methods={'bit_pairs':lambda a,b,st,L,s,t:arc(n,st,L,a,b,s,t),'carry_dp':lambda a,b,st,L,s,t:arc(n,st,L,a,b,s,t,method=dp)}
 if n!=N:methods['enumeration']=lambda a,b,st,L,s,t:sum(word(n,st+x,a,s)*word(n,st+x,b,t) for x in range(L))
 ref=[methods['bit_pairs'](*q) for q in pairs];times={k:[] for k in methods}
 for trial in range(3):
  keys=list(methods);keys=keys[trial%len(keys):]+keys[:trial%len(keys)]
  for key in keys:
   now=time.perf_counter_ns();out=[methods[key](*q) for q in pairs];elapsed=time.perf_counter_ns()-now;assert out==ref;times[key].append(elapsed/len(pairs))
 row={'n':str(n),'queries_per_batch':len(pairs),'raw_ns_per_query':times,'median_ns_per_query':{k:statistics.median(v) for k,v in times.items()}};rec['benchmarks'].append(row);print('benchmark',n if n!=N else 'full',row['median_ns_per_query'],flush=True)
rec['matrix']={'a':str(N-123),'b':str(N//3),'start':str(N-51),'length':str(N),'shifts':SHIFTS,'values':matrix};rec['environment']={'python':platform.python_version(),'machine':platform.machine()};rec['status']='PASS';rec['scope']='Exact CPU integer algorithms. No new GPU or gate synthesis; no priority claim.'
Path(__file__).with_name('receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(checks,flush=True)
