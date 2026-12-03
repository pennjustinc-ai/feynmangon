import json,random,time,statistics
from pathlib import Path
from compression import *
from spectral import certificate,cyclotomic_5pow2,remainder
from math import lcm

def main():
    start=time.perf_counter();rng=random.Random(1306);certificate();s=Synth();counts={}
    p=center(delta(0,D),B);kernels={scale:kernel(N,1<<scale,M,B) for scale in SCALES}
    assert kernels[1236]==[0]*D and kernels[512]==[-x for x in p] and kernels[1200]==[M*x for x in p]
    counts['full_width_scalar_kernel_coordinates']=3*D
    for scale,value in ((512,-1),(1200,M)):
        for j in range(9):
            d=5<<j;f=difference_fold(N,1<<scale,M,d);f[0]-=value;f[1]+=value
            assert not remainder(f,cyclotomic_5pow2(j))
    counts['cyclotomic_checks']=18
    v,sparse,k=scale256_impulse(s);assert k==768
    patterns=Counter(tuple(sorted(Counter(v[c::B]).values())) for c in range(B));assert patterns=={(1,2,2):256}
    counts['scale256_group_minima']=B;counts['scale256_convolution_coordinates']=2*D
    for _ in range(200):
        edits=[(rng.randrange(N),rng.randrange(-12,13)) for j in range(rng.randrange(1,35))]
        t=sparse_target(edits);w,k=scale512_completion(edits);f=fixed_basis_completion(edits)
        for coeff in (w,f):assert center([-Q(coeff.get(i,0)) for i in range(D)],B)==center(t,B)
        assert len(w)==k<=len(f)<=1024
        assert k==sum(5-max(Counter(t[c::B]).values()) for c in range(B))
    counts['full_width_sparse_target_trials']=200
    for a in range(D):
        w,k=scale512_completion([(a,1)]);assert w=={a:Q(-1)} and k==1
        f=fixed_basis_completion([(a,1)]);assert len(f)==(1 if a<4*B else 4)
        assert center([-Q(f.get(i,0)) for i in range(D)],B)==center(delta(a,D),B)
    counts['fixed_basis_impulse_residues']=D
    n,q,vv,w,m,b=2690,128,8,16,16,2;d=5*b
    assert unwrapped_zero_count(n,q)==4*b
    for step in (q,vv,w):
        a=[Q(0)]*d
        for i in range(n):a[i%d]+=field(i,n,step,m)
        assert center(a,b)==kernel(n,step,m,b)
    assert kernel(n,w,m,b)==[-x for x in center(delta(0,d),b)]
    counts['small_direct_fold_coordinates']=3*d
    sm=Synth(n,q,vv,m);top=[sm.top(i) for i in range(n)];den=lcm(*(x.denominator for x in top));top=[int(x*den) for x in top]
    f=[field(i,n,q,m) for i in range(n)];g=[field(i,n,w,m) for i in range(n)];t=g.copy();t[0]+=1
    coeff=[sum(top[j]*t[(i-j)%n] for j in range(n)) for i in range(n)]
    for c in range(b):
        offsets=[-coeff[c+j*b] for j in range(4)];offsets.append(-sum(offsets))
        for i in range(c,n,b):coeff[i]+=offsets[(i//b)%5]
    assert all(x==0 for x in coeff[:4*b])
    for i in range(n):assert sum(coeff[j]*f[(i-j)%n] for j in range(n))-den*g[i]==den*int(i==0)
    counts['small_full_basis_reconstruction_coordinates']=n
    edits=[(rng.randrange(N),rng.randrange(1,100)) for _ in range(12)];ts=[]
    for _ in range(3):
        t=time.perf_counter()
        for j in range(50):scale512_completion(edits)
        ts.append((time.perf_counter()-t)/50)
    rec={'status':'PASS','N':str(N),'missing_modes':1024,'scale256_minimum_non_top_translates':768,'scale512_minimum_non_top_translates':1,'scale1200_minimum_non_top_translates':1,'scale512_missing_mode_multiplier':-1,'scale1200_missing_mode_multiplier':M,'fixed_basis_size':str(N),'top_basis_size':str(N-1024),'impulse_total_support_upper_bound':str(N-1023),'scale256_total_support_upper_bound':str(N-256),'verification_counts':counts,'total_verification_units':sum(counts.values()),'scale256_group_multiplicity_pattern':list(patterns.items())[0][0],'small_analog':{'n':n,'q':q,'v':vv,'w':w,'modulus':m,'b':b},'quotient_benchmark':{'input_edits':12,'batches':3,'queries_per_batch':50,'median_seconds_per_query':statistics.median(ts)},'elapsed_seconds':time.perf_counter()-start,'scope':'exact spectral quotient support minimization; full impulse coefficient sparsity not solved; no hardware or novelty claim'}
    Path(__file__).with_name('receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec,indent=2))
if __name__=='__main__':main()
