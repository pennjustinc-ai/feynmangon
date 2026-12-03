import json,random,time,statistics,hashlib
from pathlib import Path
from synthesis import *
from spectral import certificate


def conv(f,g):
    n=len(f);return [sum(f[j]*g[(i-j)%n] for j in range(n)) for i in range(n)]


def main():
    start=time.perf_counter();rng=random.Random(1305); counts={k:0 for k in ('floor_moments','inverse_kernel','weighted_convolution','explicit_impulse_coordinates','explicit_sparse_target_coordinates','full_width_high_identity','full_width_top_nonzero','full_width_low_identity','full_width_shift_linearity','full_width_sparse_superposition')}
    for _ in range(5000):
        n=rng.randrange(100);a=rng.randrange(-300,301);b=rng.randrange(-300,301);m=rng.randrange(1,101)
        y=[(a*i+b)//m for i in range(n)];assert moments(n,a,b,m)==(sum(y),sum(i*v for i,v in enumerate(y)),sum(v*v for v in y));counts['floor_moments']+=1
    for n in range(2,51):
        for step in range(-n,n+1):
            assert sum(H(n,step,i) for i in range(n))==0
            for i in range(n):assert H(n,step,i)-H(n,step,i-step)==int(i==0)-average(n,gcd(n,step),i);counts['inverse_kernel']+=1
    for _ in range(1500):
        n=rng.randrange(2,70);A=rng.randrange(-2*n,2*n);B=rng.randrange(-2*n,2*n)
        if gcd(n,A)%gcd(n,B):continue
        i=rng.randrange(n);assert H_product(n,A,B,i)==sum(H(n,A,j)*H(n,B,i-j) for j in range(n));counts['weighted_convolution']+=1
    analogs=[(250,8,32,16),(370,32,8,256),(380,32,8,256),(700,64,8,256),(1000,32,128,16)]
    for n,q,v,M in analogs:
        s=Synth(n,q,v,M);c=list(zip(*(s.coeff(i) for i in range(n)))); f=[field(i,n,q,M) for i in range(n)];g=[field(i,n,v,M) for i in range(n)]
        # Clear coefficient denominators so independent full cyclic convolutions use integers.
        from math import lcm
        den=lcm(*(x.denominator for row in c for x in row));a,b=[[int(x*den) for x in row] for row in c]
        p,r=conv(a,f),conv(b,g)
        assert [Q(x,den) for x in p]==[int(i==0)-average(n,s.a,i)+average(n,s.b,i) for i in range(n)]
        assert [Q(x,den) for x in r]==[average(n,s.a,i)-average(n,s.b,i) for i in range(n)]
        assert [x+y for x,y in zip(p,r)]==[den]+[0]*(n-1);counts['explicit_impulse_coordinates']+=n
        edits=[(0,3),(n-1,-2),(n//3,7),(n//3,-1)]
        # Build coefficients via translation, then independent full convolution.
        a2=[sum(w*a[(i-o)%n] for o,w in edits) for i in range(n)];b2=[sum(w*b[(i-o)%n] for o,w in edits) for i in range(n)]
        assert [x+y for x,y in zip(conv(a2,f),conv(b2,g))]==[den*sum(w for o,w in edits if i==o) for i in range(n)];counts['explicit_sparse_target_coordinates']+=n
    cert=certificate();s=Synth(); n=N; a,b=s.a,s.b
    # Check two finite differences of the coefficient oracle, including singular modes.
    # (1-T^A)(1-T^B)H_A H_B = I-E_a because gcd(N,B) divides a.
    pts=[0,1,n-1,a,b,n//2,s.A%n,s.B%n,(s.A+s.B)%n]+[rng.randrange(n) for _ in range(100)]
    for i in pts:
        x=H_product(n,s.A,s.B,i)-H_product(n,s.A,s.B,i-s.A)-H_product(n,s.A,s.B,i-s.B)+H_product(n,s.A,s.B,i-s.A-s.B)
        assert x==int(i==0)-average(n,a,i);counts['full_width_high_identity']+=1
    assert s.q%5==1 and gcd(n,s.B)==5
    for _ in range(100):
        i=5*rng.randrange(n//5)+rng.choice((2,3));assert s.high(i)==0 and s.top(i)!=0;counts['full_width_top_nonzero']+=1
    # Exact folded cyclic convolution validates low-scale coefficient pattern at every residue.
    den=20*n;low=[]
    for i in range(a):
        x=s.low(i)*den;assert x.denominator==1;low.append(int(x))
    assert all(sum(low[c+j*b] for j in range(5))==0 for c in range(b))
    folded=difference_fold(n,s.v,s.M,a);nonzero=[(i,x) for i,x in enumerate(folded) if x]
    for i in range(a):
        got=sum(x*low[(i-j)%a] for j,x in nonzero)
        want=den*(average(n,a,i)-average(n,b,i)-average(n,a,i-1)+average(n,b,i-1))
        assert got==want;counts['full_width_low_identity']+=1
    # Mean-zero and folded difference prove the low component, including its constant mode.
    for _ in range(20):
        i,o=rng.randrange(n),rng.randrange(n);assert s.coeff(i,o)==s.coeff((i-o)%n);counts['full_width_shift_linearity']+=1
    edits=[(0,3),(n-1,-2),(n//3,7),(n//3,-1)]
    for _ in range(5):
        i=rng.randrange(n);x=s.target_coeff(i,edits);assert x==tuple(sum(w*s.coeff(i,o)[k] for o,w in edits) for k in range(2));counts['full_width_sparse_superposition']+=1
    # Benchmark exact oracle only. No physical interpretation.
    ix=[rng.randrange(n) for _ in range(12)];times=[];coeff=[]
    for _ in range(3):
        t=time.perf_counter();out=[s.coeff(i) for i in ix];times.append((time.perf_counter()-t)/len(ix));coeff=out
    samples=[{'index':str(i),'top':[str(x.numerator),str(x.denominator)],'low':[str(y.numerator),str(y.denominator)]} for i,(x,y) in zip(ix,coeff)]
    # Include zero and an address with nonzero low coefficient in receipt.
    samples0=[]
    for i in (0,next(i for i,x in enumerate(low) if x),n-1):
        x,y=s.coeff(i);samples0.append({'index':str(i),'top':[str(x.numerator),str(x.denominator)],'low':[str(y.numerator),str(y.denominator)]})
    rec={'status':'PASS','N':str(n),'address_bits':n.bit_length(),'top_scale':1236,'second_scale':256,'gcd_A_B':[gcd(n,s.A),gcd(n,s.B)],'top_constant_mode':str(s.total),'verification_counts':counts,'total_verification_units':sum(counts.values()),'small_analogs':analogs,'low_support_per_1280':sum(bool(x) for x in low),'low_support_full':str(sum(bool(x) for x in low)*(n//a)),'top_support_lower_bound_this_construction':str(2*n//5),'coefficient_benchmark':{'queries_per_batch':len(ix),'batch_count':3,'seconds_per_query_batches':times,'median_seconds_per_coefficient_pair':statistics.median(times)},'sample_coefficients':samples+samples0,'elapsed_seconds':time.perf_counter()-start,'scope':'symbolic two-scale convolution identity plus exact coefficient oracle; small explicit convolutions and full-width local/folded identities; no full N-length convolution, no hardware claim'}
    Path(__file__).with_name('receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps({k:v for k,v in rec.items() if k not in ('N','top_constant_mode','sample_coefficients','top_support_lower_bound_this_construction','low_support_full')},indent=2))
if __name__=='__main__':main()
