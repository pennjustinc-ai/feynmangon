"""Exact spectral quotient synthesis, not full sparse synthesis."""
from collections import Counter
from fractions import Fraction as Q
from phase1 import N
from spectral import M, difference_fold, field, unwrapped_zero_count
from synthesis import Synth
B=256; D=5*B
SCALES=(0,32,256,512,768,1024,1200,1236)
def center(a,b):
    assert len(a)==5*b
    means=[Q(sum(a[c::b]),5) for c in range(b)]
    return [x-means[i%b] for i,x in enumerate(a)]
def delta(a,d):return [Q(i==a%d) for i in range(d)]
def kernel(n,q,m,b):
    """Projected folded field from first difference, without traversal of n."""
    d=5*b;assert n%d==0
    diff=center(difference_fold(n,q,m,d),b)
    acc=Q(0);v=[]
    for x in diff:acc+=x;v.append(acc)
    assert acc==0
    k=center(v,b)
    assert all(k[i]-k[(i-1)%d]==diff[i] for i in range(d))
    return k
def convolve(a,b):
    d=len(a);assert len(b)==d
    nz=[(j,x) for j,x in enumerate(a) if x]
    return [sum((x*b[(i-j)%d] for j,x in nz),Q(0)) for i in range(d)]
def minimize(v,b):
    """Minimum support modulo vectors constant on each five-residue group."""
    out=list(v);lower=0
    for c in range(b):
        freq=Counter(v[c::b]);value,count=min(freq.items(),key=lambda kv:(-kv[1],kv[0]))
        lower+=5-count
        for r in range(c,5*b,b):out[r]-=value
    assert sum(bool(x) for x in out)==lower
    return out,lower
def sparse_target(edits,d=D):
    a=[Q(0)]*d
    for i,w in edits:a[i%d]+=Q(w)
    return a
def scale512_completion(edits,b=B):
    t=sparse_target(edits,5*b);v,k=minimize([-x for x in t],b)
    return {i:x for i,x in enumerate(v) if x},k
def fixed_basis_completion(edits,b=B):
    t=sparse_target(edits,5*b)
    return {i:t[i%b+4*b]-t[i] for i in range(4*b) if t[i%b+4*b]!=t[i]}
def scale256_impulse(s):
    a,b=s.a,s.b;v=[s.low(i)*s.n/a for i in range(a)]
    assert center(v,b)==v
    k=kernel(s.n,s.v,s.M,b)
    assert convolve(k,v)==center(delta(0,a),b)
    sparse,minimum=minimize(v,b)
    assert convolve(k,sparse)==center(delta(0,a),b)
    return v,sparse,minimum
