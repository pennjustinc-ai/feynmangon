"""Exact finite-field chart sketch, conditional on no stencil crossing the cut.
The observer stores only 2k field residues plus public configuration.
"""
from fractions import Fraction
from itertools import product
from math import gcd,comb
from secrets import randbelow
from observe import N,P,Q,M,decode_atoms,Observer

def centered(x,n):return (x+n//2)%n-n//2

def gs(V):
    U=[];mu=[[Fraction(0) for _ in V] for _ in V];norm=[]
    for i,v in enumerate(V):
        u=list(map(Fraction,v))
        for j,b in enumerate(U):
            c=sum(x*y for x,y in zip(v,b))/norm[j];mu[i][j]=c;u=[x-c*y for x,y in zip(u,b)]
        U.append(u);norm.append(sum(x*x for x in u))
    return mu,norm

def choose_multiplier(n=N,q=Q):
    """Exact 3D LLL + small combination search; result checked, not assumed optimal."""
    A=n//(2*q)*q;B=1-(n//(2*q)+1)*q
    V=[[1,A,B],[0,n,0],[0,0,n]];k=1;iterations=0
    while k<3:
        for j in reversed(range(k)):
            mu,_=gs(V);r=round(mu[k][j]);V[k]=[x-r*y for x,y in zip(V[k],V[j])]
        mu,norm=gs(V)
        if norm[k]>=(Fraction(3,4)-mu[k][k-1]**2)*norm[k-1]:k+=1
        else:V[k],V[k-1]=V[k-1],V[k];k=max(1,k-1)
        iterations+=1
    best=(abs(centered(A,n))+abs(centered(B,n)),1)
    for c in product(range(-5,6),repeat=3):
        u=sum(c[i]*V[i][0] for i in range(3))%n
        if gcd(u,n)!=1:continue
        a=centered(u*A,n);b=centered(u*B,n)
        best=min(best,(abs(a)+abs(b),u))
    W,u=best;a=centered(u*A,n);b=centered(u*B,n)
    assert a and b and W==abs(a)+abs(b) and gcd(u,n)==1
    return u,a,b,iterations

class Chart:
    def __init__(self,n,q,k,u,offset=None,p=P):
        assert n%2==0 and n<p and 0<n//(2*q)<M and 0<=k and 2*k+1<p and gcd(n,u)==1
        self.n,self.q,self.k,self.u,self.p=n,q,k,u%n,p
        self.offset=randbelow(n) if offset is None else offset%n
        self.A=n//(2*q)*q;self.B=1-(n//(2*q)+1)*q
        self.a=centered(u*self.A,n);self.b=centered(u*self.B,n)
        assert self.a and self.b and self.width<n
        self.state=[0]*(2*k)
    @property
    def width(self):return abs(self.a)+abs(self.b)
    def x(self,i):return (self.u*i+self.offset)%self.n
    def safe(self,i):
        x=self.x(i)
        return -(min(0,self.a)+min(0,self.b))<=x<self.n-max(0,self.a)-max(0,self.b)
    def atom(self,i,w):
        x=self.x(i);v=w*x*x%self.p
        for j in range(len(self.state)):
            self.state[j]=(self.state[j]+v)%self.p;v=v*x%self.p
    def update(self,i,w):
        """Structured coefficient write. Correct sketch even on a bad chart."""
        assert 0<=i<self.n and isinstance(w,int)
        for shift,sign in ((0,1),(self.A,-1),(self.B,-1),(self.A+self.B,1)):
            self.atom((i+shift)%self.n,sign*w)
    def update_raw(self,i,w):
        """Raw field point update; h shifted by -q gives D_A D_B c."""
        assert 0<=i<self.n and isinstance(w,int)
        for shift,sign in ((-self.q,1),(1-self.q,-1),(0,-1),(1,1)):
            self.atom((i+shift)%self.n,sign*w)
    def snapshot(self):return tuple(self.state)
    def ordinary_moments(self):
        p=self.p;d=2*self.k+1
        v=[0,0]+[(pow(self.a+self.b,j,p)-pow(self.a,j,p)-pow(self.b,j,p))%p for j in range(2,d+1)]
        out=[]
        for j,r in enumerate(self.state,2):
            c=(r-sum(comb(j,t)*v[j-t]*out[t] for t in range(j-2)))%p
            out.append(c*pow(comb(j,2)*v[2]%p,-1,p)%p)
        return out
    def recover(self,bound):
        assert 0<=bound<self.p//2
        atoms=decode_atoms(self.ordinary_moments(),self.p,self.n,self.k)
        inv=pow(self.u,-1,self.n);out={((x-self.offset)*inv)%self.n:(w if w<=self.p//2 else w-self.p) for x,w in atoms.items()}
        if not all(self.safe(i) and 0<abs(w)<=bound for i,w in out.items()):raise ValueError('unsafe or out-of-bound candidate')
        check=Chart(self.n,self.q,self.k,self.u,self.offset,self.p)
        for i,w in out.items():check.update(i,w)
        if check.snapshot()!=self.snapshot():raise ValueError('sketch mismatch')
        return out

def majority_decode(charts,bound):
    """For 2k+1 cuts with disjoint bad sets, strict majority is correct."""
    votes={}
    for ch in charts:
        try:c=tuple(sorted(ch.recover(bound).items()))
        except (ValueError,AssertionError,RuntimeError, __import__('subprocess').SubprocessError):continue
        votes[c]=votes.get(c,0)+1
        if 2*votes[c]>len(charts):return dict(c)
    raise ValueError('no majority')
