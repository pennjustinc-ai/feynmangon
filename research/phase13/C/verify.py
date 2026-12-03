import sys; sys.set_int_max_str_digits(0) if hasattr(sys,'set_int_max_str_digits') else None
import json,random,time,platform
from pathlib import Path
from phase1 import N
from quantized import SHIFTS,affine,dp
from gram import *
r=random.Random(1303);checks={};t0=time.perf_counter()
def enumerate_matrix(n,z,L,fields):
    v=[[f.value(n,i) for i in range(z,z+L)] for f in fields]
    return [[dot(a,b) for b in v] for a in v]
def cert(K):
    L,D=ldl(K);m=len(K)
    assert all(sum(L[i][k]*D[k]*L[j][k] for k in range(min(i,j)+1))==K[i][j] for i in range(m) for j in range(m))
    return sum(d>0 for d in D)
for trial in range(100):
    n=r.randrange(3,60);z=r.randrange(n);L=r.choice([0,n,r.randrange(n+1)])
    fs=[Field(r.randrange(n),r.randrange(6),r.randrange(1,6)) for _ in range(5)]
    f=fs[0];fs += [f,Field(f.origin,f.shift,f.width,((r.randrange(n),1),))]
    K=Gram(n,z,L).matrix(fs);assert K==Gram(n,z,L,affine).matrix(fs)==enumerate_matrix(n,z,L,fs)
    rank=cert(K);x=[r.randrange(-5,6) for _ in fs];b=matvec(K,x);y=norm2(K,x)
    c,err=project(K,b,y);assert err==0 and norm2(K,[a-b for a,b in zip(c,x)])==0
    assert norm2(K,[1,0,0,0,0,-1,0])==0
    target=Field(r.randrange(n),r.randrange(6),3);g=Gram(n,z,L);b=[g.inner(f,target) for f in fs];c,err=project(K,b,g.inner(target,target));assert err==sum((target.value(n,i)-sum(a*f.value(n,i) for a,f in zip(c,fs)))**2 for i in range(z,z+L))
checks['small_gram_projection_cases']=100
print('small checks passed',flush=True)
a,b=0,N//3;fs=[Field(o,s) for o in (a,b) for s in SHIFTS];fs += [fs[0],Field(a,0,32,((N-1,1),))]
g=Gram(N,0,N);t=time.perf_counter();K=g.matrix(fs);dt=time.perf_counter()-t
print('full matrix dp',dt,g.calls,g.hits,flush=True)
g2=Gram(N,N-11,N,affine);t=time.perf_counter();K2=g2.matrix(fs);dt2=time.perf_counter()-t;assert K==K2
rank=cert(K);rank16=cert([row[:16] for row in K[:16]])
assert distance2(K,0,16)==0 and distance2(K,0,17)==1
x=[r.randrange(-5,6) for _ in fs];c,err=project(K,matvec(K,x),norm2(K,x));assert err==0 and norm2(K,[a-b for a,b in zip(c,x)])==0
base=[row[:16] for row in K[:16]];c,res=project(base,[K[i][17] for i in range(16)],K[17][17]);assert 0<res<=1
for i in range(len(fs)):
 for j in range(len(fs)):
    assert K[i][j]**2<=K[i][i]*K[j][j] and distance2(K,i,j)>=0
checks['full_gram_entries_crosschecked']=len(fs)*(len(fs)+1)//2
for _ in range(12):
    a,b,z=[r.randrange(N) for j in range(3)];s,t=r.choice(SHIFTS),r.choice(SHIFTS);f=Field(a,s);h=Field(b,t)
    assert Gram(N,0,N).inner(f,h)==arc(N,z,N,a,b,s,t,method=affine)
checks['full_invariance_uncached']=12
for _ in range(4):
    z=r.randrange(N);L=r.randrange(1,N);f=Field(r.randrange(N),r.choice(SHIFTS));h=Field(r.randrange(N),r.choice(SHIFTS),32,tuple(sorted({z:7,(z+L)%N:3}.items())))
    K3=Gram(N,z,L).matrix([f,h]);assert K3==Gram(N,z,L,affine).matrix([f,h]);cert(K3)
checks['full_regional_gram_cases']=4
from correlation import correlation
for n in range(4,42,2):
    assert cert([[correlation(n,i,j) for j in range(n)] for i in range(n)])==n//2+1
checks['even_cycle_distance_rank_cases']=19
print('rank',rank16,rank,'residual float',float(res),flush=True)
receipt={'status':'PASS','phase':'13C','seed':1303,'checks':checks,'n':str(N),'dictionary':[{'origin':str(f.origin),'shift':f.shift,'width':f.width,'masks':[[str(i),v] for i,v in f.masks]} for f in fs],'matrix':[[str(v) for v in row] for row in K],'rank_base':rank16,'rank_augmented':rank,'duplicate_squared_distance':0,'edited_squared_distance':1,'projection_residual':str(res),'projection_residual_approx':float(res),'exact_projection_coefficients':[str(v) for v in c],'timings':{'dp_seconds':dt,'periodic_seconds':dt2,'unique_base_calls':g.calls,'cache_hits':g.hits,'elapsed_seconds':time.perf_counter()-t0},'environment':platform.python_version(),'scope':'CPU exact arithmetic; no GPU, circuit synthesis or novelty certification'}
Path(__file__).with_name('receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(checks,flush=True)
