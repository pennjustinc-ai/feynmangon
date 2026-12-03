"""Exact top-only synthesis: sparse targets, kernel distance, optimal orbit dipole."""
from collections import defaultdict
from fractions import Fraction as Q
from math import gcd
from phase1 import N
from synthesis import H,H_product,average
from spectral import field

class Top:
    def __init__(self,n=N,q=1<<1236,M=1<<32):
        self.n,self.q,self.M=n,q,M
        h=n//2;m,r=divmod(h,q)
        self.m=m;self.A=m*q;self.B=1-(m+1)*q
        self.b=gcd(n,q);self.d=gcd(n,self.A)
        assert n%2==0 and 0<m<M and self.d==5*self.b and gcd(n,self.B)==5
        assert q%5==1 and self.b%2==0 and self.b&(self.b-1)==0 and (n//self.b)%2==1
        self.L=n//self.d
        self.total=2*(q*m*(m-1)//2+(r+1)*m)-m
    def inverse(self,i):
        n,q=self.n,self.q
        return sum(sign*H_product(n,self.A,self.B,i+q-shift) for shift,sign in ((0,1),(1,-1),(q,-1),(q+1,1)))+(average(n,self.b,i)-average(n,1,i))/self.m+average(n,1,i)/self.total
    def admissible(self,edits):
        fold=defaultdict(Q)
        for i,w in edits:fold[i%self.d]+=Q(w)
        return all(fold[c+j*self.b]==fold[c] for c in {i%self.b for i in fold} for j in range(5))
    def sparse_coeff(self,i,edits):
        edits=list(edits)
        if not self.admissible(edits):raise ValueError('target has nonzero missing-mode component')
        return sum((Q(w)*self.inverse(i-a) for a,w in edits),Q(0))
    def dipole(self,i,a=0):
        x=i-a;n,q,B=self.n,self.q,self.B
        return H(n,B,x+q)-H(n,B,x+q-1)-H(n,B,x)+H(n,B,x-1)
    def optimal_dipole(self,i,a=0):
        x=(i-a)%self.n;c=x%self.b
        # Choose i0 in [0,5b), i0=0 mod 5 and i0=c mod b.
        i0=5*((c*pow(5,-1,self.b))%self.b)
        r=x%5
        if r==0:anchor=i0
        elif r==4:anchor=i0-self.q
        elif r==1:anchor=i0+self.q
        else:return Q(0)
        return self.dipole(x)-self.dipole(anchor)
    def dipole_minimum(self):return 3*self.n//5-3*self.b
    def stencil(self,seeds):
        return (shift_filter(seeds,self.n,(self.A,self.B)),
                { (i-self.q)%self.n:v for i,v in shift_filter(seeds,self.n,(1,self.q)).items()})

def clean(edits,n):
    out=defaultdict(Q)
    for i,w in edits:out[i%n]+=Q(w)
    return {i:v for i,v in out.items() if v}

def shift_filter(edits,n,steps):
    out=clean(edits,n)
    for k in steps:out=clean(list(out.items())+[(i+k,-w) for i,w in out.items()],n)
    return out

def eval_sparse_field(top,coeff,i):
    return sum((v*field(i-a,top.n,top.q,top.M) for a,v in coeff.items()),Q(0))
