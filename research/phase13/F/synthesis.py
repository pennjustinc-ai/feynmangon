"""Exact coefficient oracle for two-scale cyclic impulse synthesis. No N-length allocation."""
from fractions import Fraction as Q
from math import gcd
from phase1 import N
from spectral import difference_fold, field


def moments(n,a,b,m):
    """sum y, i*y, y*y for y=floor((a*i+b)/m), 0<=i<n.
    Euclidean recursion on the modulus, explicit stack; signed a,b allowed.
    """
    assert n>=0 and m>0
    stack=[]
    while True:
        A,a=divmod(a,m); B,b=divmod(b,m)
        s1=n*(n-1)//2;s2=n*(n-1)*(2*n-1)//6
        h=(a*(n-1)+b)//m if n else 0
        stack.append((n,A,B,s1,s2,h))
        if h==0:break
        n,a,b,m=h,m,m-b+a-1,a
    f=g=j=0
    while stack:
        n,A,B,s1,s2,h=stack.pop()
        if h:
            f,g,j=n*h-f,h*s1-(j-f)//2,n*h*h-2*g-f
        f,g,j=(f+A*s1+B*n, g+A*s2+B*s1,
                j+2*A*g+2*B*f+A*A*s2+2*A*B*s1+B*B*n)
    return f,g,j


def H(n,step,i):
    """Zero-mean inverse of 1-T^step on its nonconstant orbit modes."""
    d=gcd(n,step); L=n//d;i%=n
    if i%d or L==1:return Q(0)
    j=(i//d*pow(step//d,-1,L))%L
    return Q(L-1-2*j,2*L)


def H_product(n,A,B,i):
    """Coefficient of H_A H_B for gcd(n,B) | gcd(n,A)."""
    d,e=gcd(n,A),gcd(n,B);assert d%e==0
    L,K=n//d,n//e;i%=n
    if i%e or L==1 or K==1:return Q(0)
    inv=pow(B//e,-1,K)
    r=(i//e*inv)%K;s=(-A//e*inv)%K # -A/e * inv, A divisible by e
    f,g,_=moments(L,s,r,K)
    S1=L*(L-1)//2;S2=L*(L-1)*(2*L-1)//6
    sk=s*S1+r*L-K*f;sjk=s*S2+r*S1-K*g
    # sum (L-1-2*j)(K-1-2*k_j); constant terms sum to zero.
    return Q(4*sjk-2*(L-1)*sk,4*L*K)


def average(n,d,i):return Q(d,n) if i%d==0 else Q(0)

class Synth:
    """Full N or small analog with the same 5-group completion structure."""
    def __init__(self,n=N,q=1<<1236,v=1<<256,M=1<<32):
        self.n,self.q,self.v,self.M=n,q,v,M
        m=n//(2*q);a,b,c=gcd(n,m*q),gcd(n,q),gcd(n,(m+1)*q-1)
        assert n%2==0 and 0<m<M and a==5*b and a%c==0
        ell=n//(2*v)
        assert v%b==0 and gcd(a,v)==b and ell%5==3 and (ell//M)%5==0 and M%5==1 and gcd(a,v+1)==1
        self.m,self.a,self.b=m,a,b
        self.A=m*q;self.B=1-(m+1)*q
        # constant Fourier mode: sum of the two halves, accounting for endpoints
        h=n//2; t,r=divmod(h,q)
        self.total=2*(q*t*(t-1)//2+(r+1)*t)-t
        assert self.total>0
    def high(self,i):
        n,q=self.n,self.q
        # T^-q (1-T)(1-T^q) H_A H_B
        return sum(sign*H_product(n,self.A,self.B,i+q-shift) for shift,sign in ((0,1),(1,-1),(q,-1),(q+1,1)))
    def top(self,i):
        n,b=self.n,self.b
        return self.high(i)+(average(n,b,i)-average(n,1,i))/self.m+average(n,1,i)/self.total
    def low(self,i):
        # W component, folded a-period inverse of B(y)=-(1+y), y=T^v.
        n,a,b,v=self.n,self.a,self.b,self.v
        def hp(x):return H(a,v+1,x)-sum(H(a,v+1,x-j*b) for j in range(5))/5
        return -Q(a,2*n)*sum((-1)**j*(hp(i-(j+1)*v)-hp(i-(j+1)*v-1)) for j in range(5))
    def coeff(self,i,origin=0):return self.top(i-origin),self.low(i-origin)
    def target_coeff(self,i,edits):
        """Finite linear combination of impulses (integer/rational weights)."""
        c=[Q(0),Q(0)]
        for origin,w in edits:
            a,b=self.coeff(i,origin);c[0]+=w*a;c[1]+=w*b
        return tuple(c)

if __name__=='__main__':
    s=Synth();print(s.coeff(0))
