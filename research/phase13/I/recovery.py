"""Exact sparse recovery from regional filtered energy and point observations."""
from collections import defaultdict
from fractions import Fraction as Q
from bisect import bisect_left
from math import gcd
from optimal import clean, shift_filter, eval_sparse_field

def filtered_point(t,point,i):
    n,q=t.n,t.q
    return point(i%n)-point((i-1)%n)-point((i-q)%n)+point((i-q-1)%n)

def locate(n,energy,sample,cap):
    e=Q(energy(0,n)); calls=1; out={}
    if e<0:raise ValueError('negative energy')
    stack=[(0,n,e)] if e else []
    while stack:
        l,r,e=stack.pop()
        if r-l==1:
            v=Q(sample(l))
            if not v or v*v!=e:raise ValueError('inconsistent singleton')
            out[l]=v
            if len(out)>cap:raise ValueError('support exceeds budget')
            continue
        m=(l+r)//2; a=Q(energy(l,m));calls+=1
        if not 0<=a<=e:raise ValueError('inconsistent child energy')
        if a:stack.append((l,m,a))
        if e-a:stack.append((m,r,e-a))
    return out,calls

def integrate(n,step,rhs,budget):
    d=gcd(n,step);L=n//d
    if not 2*budget<L:raise ValueError('outside orbit majority promise')
    if L==1:
        if rhs:raise ValueError('invalid identity rhs')
        return {}
    inv=pow(step//d,-1,L); groups=defaultdict(dict);out={}
    for i,w in rhs.items():
        r=i%d;groups[r][((i-r)//d*inv)%L]=Q(w)
    for r,ev in groups.items():
        if sum(ev.values()):raise ValueError('nonzero orbit sum')
        pos=sorted(ev);v=Q(0);pieces=[];weights=defaultdict(int)
        for j,p in enumerate(pos):
            v+=ev[p];end=pos[j+1] if j+1<len(pos) else pos[0]+L
            pieces.append((p,end,v));weights[v]+=end-p
        zero=max(weights,key=weights.get)
        if 2*weights[zero]<=L or len(out)+L-weights[zero]>budget:raise ValueError('sparse promise failed')
        for p,end,v in pieces:
            if v!=zero:
                for j in range(p,end):out[(r+j*step)%n]=v-zero
    if shift_filter(out.items(),n,(step,))!=rhs:raise ValueError('difference mismatch')
    return out

def recover(t,point,energy,k):
    """Promise: y=f*c, support(c)<=k, 4k<t.L. No hidden descriptor access."""
    if not 0<=k or not 4*k<t.L:raise ValueError('outside recovery promise')
    h,calls=locate(t.n,energy,lambda i:filtered_point(t,point,i),4*k)
    u=integrate(t.n,t.A,{(i-t.q)%t.n:v for i,v in h.items()},2*k)
    c=integrate(t.n,t.B,u,k)
    assert calls<=1+len(h)*(t.n-1).bit_length()
    return c,dict(energy_queries=calls,original_point_queries=4*len(h),filtered_support=len(h),recovered_support=len(c))

class SparseObserver:
    """Synthetic oracle, hidden sparse descriptor, precomputed stencil energy."""
    def __init__(self,t,c):
        self.t=t;self._c=dict(c);h={(i+t.q)%t.n:v for i,v in shift_filter(c.items(),t.n,(t.A,t.B)).items()}
        self._p=sorted(h);self._s=[Q(0)]
        for i in self._p:self._s.append(self._s[-1]+h[i]**2)
    def point(self,i):return eval_sparse_field(self.t,self._c,i)
    def energy(self,l,r):return self._s[bisect_left(self._p,r)]-self._s[bisect_left(self._p,l)]

class DenseObserver:
    """Independent small-cycle reference, explicit raw field and filtered energy."""
    def __init__(self,t,c):
        self.y=[eval_sparse_field(t,c,i) for i in range(t.n)];self.s=[Q(0)]
        for i in range(t.n):self.s.append(self.s[-1]+filtered_point(t,self.point,i)**2)
    def point(self,i):return self.y[i%len(self.y)]
    def energy(self,l,r):return self.s[r]-self.s[l]

def energy_from_correlations(t,l,r,corr):
    """corr(l,r,a,b)=sum y(i-a)y(i-b), l<=i<r; ten queries."""
    shifts=[(0,1),(1,-1),(t.q,-1),(t.q+1,1)]
    return sum((1 if i==j else 2)*w*v*corr(l,r,a,b) for i,(a,w) in enumerate(shifts) for j,(b,v) in enumerate(shifts) if i<=j)
