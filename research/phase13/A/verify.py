import json,random,time,statistics,platform
from correlation import *
r=random.Random(130013); rec={'phase':'13A','seed':130013,'checks':{},'benchmarks':[]}
c=0
for n in range(3,129):
    for k in range(n):
        expected=sum(d(n,i,0)*d(n,i,k) for i in range(n))
        assert correlation(n,0,k)==arc_product(n,0,n,0,k)==expected;c+=1
rec['checks']['all_shifts_small_cycles']=c
c=0
for n in range(3,20):
    for k in range(n):
        for st in range(n):
            expected=0
            for length in range(n+1):
                assert arc_product(n,st,length,0,k)==expected;c+=1
                expected+=d(n,st+length,0)*d(n,st+length,k)
rec['checks']['exhaustive_small_arc_products']=c
for _ in range(1000):
    n=r.randrange(3,100);a,b=[r.randrange(n) for j in range(2)]
    A={r.randrange(n):r.randrange(-100,101) for j in range(12)};B={r.randrange(n):r.randrange(-100,101) for j in range(12)}
    expected=sum((d(n,i,a)+A.get(i,0))*(d(n,i,b)+B.get(i,0)) for i in range(n))
    assert corrected(n,a,b,A,B)==expected
    x=r.getrandbits(64);assert reversible_xor(n,a,b,A,B,reversible_xor(n,a,b,A,B,x,64),64)==x
rec['checks']['sparse_correction_and_xor_roundtrips']=1000
for j in range(512):
    a,b,s=[r.randrange(N) for _ in range(3)]; L=r.randrange(N+1);k=r.randrange(L+1)
    assert correlation(N,a,b)==arc_product(N,s,N,a,b)
    assert arc_product(N,s,L,a,b)==arc_product(N,s,k,a,b)+arc_product(N,s+k,L-k,a,b)
    assert correlation(N,a,b)==correlation(N,b,a)
rec['checks']['full_width_identity_trials']=512
for k in [0,1,N//2-1,N//2,N-1]: assert correlation(N,0,k)==arc_product(N,0,N,0,k)
rec['checks']['full_width_boundary_cases']=5
r2=random.Random(130014)
for t in range(256):
    a,b=[r2.randrange(N) for _ in range(2)]
    A={r2.randrange(N):r2.randrange(-2**32,2**32) for _ in range(12)}
    B={r2.randrange(N):r2.randrange(-2**32,2**32) for _ in range(12)}
    B[next(iter(A))]=17
    expected=arc_product(N,0,N,a,b)+sum((d(N,i,a)+A.get(i,0))*(d(N,i,b)+B.get(i,0))-d(N,i,a)*d(N,i,b) for i in A.keys()|B.keys())
    assert corrected(N,a,b,A,B)==expected
    w=3*N.bit_length()+2;x=r2.getrandbits(w)
    assert reversible_xor(N,a,b,A,B,reversible_xor(N,a,b,A,B,x,w),w)==x
rec['checks']['full_width_sparse_correction_and_xor_roundtrips']=256
for n in [1000,10000,100000,N]:
    pairs=[(r.randrange(n),r.randrange(n)) for _ in range(32)]
    methods={'cubic':lambda a,b:correlation(n,a,b),'piecewise_baseline':lambda a,b:arc_product(n,0,n,a,b)}
    if n!=N:methods['enumeration']=lambda a,b:sum(d(n,i,a)*d(n,i,b) for i in range(n))
    ref=[methods['cubic'](*p) for p in pairs]; times={name:[] for name in methods}
    for trial in range(3):
        for name in list(methods)[trial%len(methods):]+list(methods)[:trial%len(methods)]:
            f=methods[name];t=time.perf_counter_ns();out=[f(*p) for p in pairs];elapsed=time.perf_counter_ns()-t
            assert out==ref;times[name].append(elapsed/len(pairs))
    row={'n':str(n),'n_bits':n.bit_length(),'queries_per_trial':len(pairs),'trials':3,'median_ns_per_query':{k:statistics.median(v) for k,v in times.items()},'raw_ns_per_query':times};rec['benchmarks'].append(row);print(n if n!=N else 'Feynmangon',row['median_ns_per_query'],flush=True)
z=correlation(N,0,N//3);rec['full_width_example']={'offset':str(N//3),'result':str(z),'result_bits':z.bit_length(),'result_digits':len(str(z))}
rec['environment']={'python':platform.python_version(),'platform':platform.machine()};rec['status']='PASS';rec['scope']='CPU exact integer prototype; no new GPU, gate compilation or physical-energy experiment. Timings are implementation-specific.'
open('receipt.json','w').write(json.dumps(rec,indent=2)+'\n');print(rec['checks'])
