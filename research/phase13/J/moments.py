"""Exact support-moment and signed-moment recovery; Python standard library."""
from fractions import Fraction as Q
from math import isqrt
from recovery import filtered_point, integrate
from optimal import shift_filter


def primes():
    p=257
    while True:
        if all(p%d for d in range(3,isqrt(p)+1,2)): yield p
        p+=2


def eval_poly(a,x,m=None):
    v=0
    for c in a:
        v=v*x+c
        if m is not None:v%=m
    return v


def newton(moments):
    s=len(moments)-1
    if moments[0]!=s:raise ValueError('count mismatch')
    a=[1]
    for j in range(1,s+1):
        v,r=divmod(-sum(a[j-i]*moments[i] for i in range(1,j+1)),j)
        if r:raise ValueError('nonintegral polynomial')
        a.append(v)
    return a


def integer_roots(a,n):
    """Promised monic polynomial with distinct roots in [0,n). Exact checked lift.
    No scanning addresses. Prime selection is data dependent; finite fallback scans
    primes only until a separating prime is found. Off-model input not promised.
    """
    s=len(a)-1
    if s==0:return [],dict(primes_tested=0,prime=0,lift_steps=0)
    if s==1:
        r=-a[1]
        if not 0<=r<n:raise ValueError('root outside range')
        return [r],dict(primes_tested=0,prime=0,lift_steps=0)
    attempts=0
    for p in primes():
        if p<s:continue
        attempts+=1
        ap=[x%p for x in a]
        rs=[x for x in range(p) if eval_poly(ap,x,p)==0]
        if len(rs)==s:break
        # finite rejection guard for malformed input (not part of theorem)
        if attempts>max(1000,s*(s-1)*n.bit_length()//16+1):raise ValueError('no separating prime')
    deriv=[(s-j)*x for j,x in enumerate(a[:-1])]
    modulus=p;steps=0
    while modulus<n:
        modulus2=modulus*modulus
        am=[x%modulus2 for x in a];dm=[x%modulus2 for x in deriv]
        rs=[(x-eval_poly(am,x,modulus2)*pow(eval_poly(dm,x,modulus2),-1,modulus2))%modulus2 for x in rs]
        modulus=modulus2;steps+=1
    if any(not 0<=x<n or eval_poly(a,x) for x in rs) or len(set(rs))!=s:raise ValueError('invalid integer roots')
    return sorted(rs),dict(primes_tested=attempts,prime=p,lift_steps=steps)


def finish(t,h,k):
    u=integrate(t.n,t.A,{(i-t.q)%t.n:v for i,v in h.items()},2*k)
    return integrate(t.n,t.B,u,k)


def recover_support(t,point,moment,k):
    if not 0<=k or not 4*k<t.L:raise ValueError('outside promise')
    s=moment(0)
    if not isinstance(s,int) or not 0<=s<=4*k:raise ValueError('invalid support count')
    ms=[s]+[moment(j) for j in range(1,s+1)]
    roots,stats=integer_roots(newton(ms),t.n)
    h={x:Q(filtered_point(t,point,x)) for x in roots}
    if any(not v for v in h.values()):raise ValueError('zero at predicted support')
    return finish(t,h,k),dict(moment_queries=s+1,point_queries=4*s,support=s,moment_payload_bits=sum(max(1,x.bit_length()) for x in ms),**stats)


def bm(seq):
    """Exact Berlekamp–Massey over Q; returns monic polynomial descending."""
    C=[Q(1)];B=[Q(1)];L=0;m=1;b=Q(1)
    for n,v in enumerate(seq):
        d=v+sum(C[i]*seq[n-i] for i in range(1,L+1))
        if not d:m+=1;continue
        old=C[:];factor=d/b
        if len(C)<len(B)+m:C += [Q(0)]*(len(B)+m-len(C))
        for j,x in enumerate(B):C[j+m]-=factor*x
        if 2*L<=n:L=n+1-L;B=old;b=d;m=1
        else:m+=1
    return C[:L+1]


def recover_signed(t,moment,k):
    """Signed linear power moments; exact rational BM, weights via rational generating function."""
    if not 0<=k or not 4*k<t.L:raise ValueError('outside promise')
    ms=[Q(moment(j)) for j in range(8*k)]
    a=bm(ms)
    if any(x.denominator!=1 for x in a) or len(a)>4*k+1:raise ValueError('invalid annihilator')
    a=[int(x) for x in a];roots,stats=integer_roots(a,t.n);s=len(roots)
    # Lagrange polynomial weights: sum_i h_i L_x(i)=h_x.
    h={}
    for x in roots:
        q=[1]
        for v in a[1:-1]:q.append(v+x*q[-1])
        denom=eval_poly(q,x)
        h[x]=sum((Q(v)*ms[s-1-j] for j,v in enumerate(q)),Q(0))/denom
    if any(not v for v in h.values()) or any(sum((v*x**j for x,v in h.items()),Q(0))!=u for j,u in enumerate(ms)):raise ValueError('moment mismatch')
    return finish(t,h,k),dict(moment_queries=len(ms),point_queries=0,support=s,**stats)


class MomentObserver:
    """Synthetic: builds hidden h directly, moment access does not enumerate N."""
    def __init__(self,t,c):
        from recovery import SparseObserver
        self.base=SparseObserver(t,c)
        self.h={(i+t.q)%t.n:v for i,v in shift_filter(c.items(),t.n,(t.A,t.B)).items()}
    def point(self,i):return self.base.point(i)
    def energy(self,l,r):return self.base.energy(l,r)
    def support_moment(self,j):return sum(x**j for x in self.h)
    def signed_moment(self,j):return sum((v*x**j for x,v in self.h.items()),Q(0))
    def modular_moment(self,j,M):return sum(pow(x,j,M) for x in self.h)%M


class DenseMomentObserver:
    def __init__(self,t,c):
        from recovery import DenseObserver
        self.base=DenseObserver(t,c)
        self.h={i:v for i in range(t.n) if (v:=filtered_point(t,self.base.point,i))}
    def point(self,i):return self.base.point(i)
    def support_moment(self,j):return sum(x**j for x in self.h)
    def signed_moment(self,j):return sum((v*x**j for x,v in self.h.items()),Q(0))
    def modular_moment(self,j,M):return sum(pow(x,j,M) for x in self.h)%M


def modular_newton(ms,M):
    a=[1]
    for j in range(1,len(ms)):
        a.append((-sum(a[j-i]*ms[i] for i in range(1,j+1))*pow(j,-1,M))%M)
    return a


def recover_modular(t,point,count,moment,k):
    """Moment callback(j,M) returns support power sum mod M. Prime screening is adaptive."""
    if not 0<=k or not 4*k<t.L:raise ValueError('outside promise')
    s=count()
    if not isinstance(s,int) or not 0<=s<=4*k:raise ValueError('invalid support count')
    calls=1;bits=max(1,s.bit_length());attempts=steps=0;p=0
    if s==0:return {},dict(moment_queries=calls,point_queries=0,support=0,moment_payload_bits=bits,primes_tested=0,prime=0,lift_steps=0)
    for p in primes():
        if p<=s:continue
        attempts+=1
        ms=[s]+[moment(j,p) for j in range(1,s+1)]
        calls+=s;bits+=s*p.bit_length() # fixed-width payload budget, including zero values
        ap=modular_newton(ms,p)
        rs=[x for x in range(p) if eval_poly(ap,x,p)==0]
        if len(rs)==s:break
        if attempts>max(1000,s*(s-1)*t.n.bit_length()//16+1):raise ValueError('no separating prime')
    M=p;exponent=1
    while M<t.n:M*=p;exponent+=1
    if M!=p:
        ms=[s]+[moment(j,M) for j in range(1,s+1)]
        calls+=s;bits+=s*M.bit_length()
    a=modular_newton(ms,M);deriv=[(s-j)*x for j,x in enumerate(a[:-1])]
    modulus=p;e=1
    while e<exponent:
        e=min(2*e,exponent);modulus=p**e;steps+=1
        am=[x%modulus for x in a];dm=[x%modulus for x in deriv]
        rs=[(x-eval_poly(am,x,modulus)*pow(eval_poly(dm,x,modulus),-1,modulus))%modulus for x in rs]
    if any(not 0<=x<t.n or eval_poly(a,x,M) for x in rs) or len(set(rs))!=s:raise ValueError('invalid lifted roots')
    h={x:Q(filtered_point(t,point,x)) for x in rs}
    if any(not v for v in h.values()):raise ValueError('zero at predicted support')
    return finish(t,h,k),dict(moment_queries=calls,point_queries=4*s,support=s,moment_payload_bits=bits,primes_tested=attempts,prime=p,lift_steps=steps)
