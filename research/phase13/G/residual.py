"""Exact orbit differences of top synthesis coefficients and support bounds."""
from fractions import Fraction as Q
from math import gcd
from synthesis import Synth, H, moments
from spectral import field
from phase1 import N
M=1<<32

def progression_H(n,step,x,stride,count):
    """Sum H_step(x-j*stride), 1<=j<=count, without enumeration."""
    assert count>=0
    d=gcd(n,step); K=n//d
    if count==0 or K==1:return Q(0)
    g=gcd(stride,d)
    if x%g:return Q(0)
    p=d//g
    j0=(x//g*pow(stride//g,-1,p))%p if p>1 else 0
    if j0==0:j0=p
    if j0>count:return Q(0)
    L=(count-j0)//p+1
    inv=pow(step//d,-1,K)
    r=((x-j0*stride)//d*inv)%K
    s=(-(p*stride//d)*inv)%K
    F,_,_=moments(L,s,r,K)
    total=L*r+s*L*(L-1)//2-K*F
    return Q(L*(K-1)-2*total,2*K)

class Residual:
    def __init__(self,n=N,q=1<<1236,w=1<<512,M=M,alpha=Q(-1)):
        self.n,self.q,self.w,self.M,self.alpha=n,q,w,M,Q(alpha)
        self.m=n//(2*q);self.A=self.m*q;self.B=1-(self.m+1)*q
        self.l=n//(2*w);self.wraps=self.l//M
    def first(self,i):
        n,w,M=self.n,self.w,self.M
        out=0
        for weight,step,count in ((1,w,self.l),(-M,w*M,self.wraps)):
            x=i%n; y=(1-i)%n
            out+=weight*(int(x%step==0 and 1<=x//step<=count)-int(y%step==0 and 1<=y//step<=count))
        return out
    def dr(self,i):
        return int(i%self.n==0)-int(i%self.n==1)-self.alpha*self.first(i)
    def filtered(self,i):
        n,B,w,M=self.n,self.B,self.w,self.M
        value=H(n,B,i)-H(n,B,i-1)
        for weight,step,count in ((1,w,self.l),(-M,w*M,self.wraps)):
            value-=self.alpha*weight*(progression_H(n,B,i,step,count)-progression_H(n,B,i-1,-step,count))
        return value
    def difference(self,i,origin=0):
        """Return c(i)-c(i-A), independent of nullspace gauge."""
        i-=origin
        return self.filtered(i+self.q)-self.filtered(i)
    def lower_bound(self):
        """Lower bound on top translate count for same-origin completion."""
        assert self.w>1 and self.alpha and self.m<self.M
        return (2*self.l+2+2*self.m-1)//(2*self.m)
    def local_check(self,i):
        return self.difference(i)-self.difference(i-self.B)==self.dr(i+self.q)-self.dr(i)
