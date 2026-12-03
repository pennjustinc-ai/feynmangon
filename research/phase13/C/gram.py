"""Exact finite-dictionary linear algebra on succinct cyclic fields."""
from dataclasses import dataclass
from fractions import Fraction as Q
from quantized import word, arc, dp, affine

@dataclass(frozen=True)
class Field:
    origin: int
    shift: int
    width: int = 32
    masks: tuple = ()
    def validate(self,n):
        if not (0<=self.origin<n and self.shift>=0 and self.width>0): raise ValueError('invalid field')
        if tuple(sorted(dict(self.masks).items()))!=self.masks or any(not(0<=i<n and 0<v<1<<self.width) for i,v in self.masks):raise ValueError('masks must be sorted unique nonzero canonical entries')
    def value(self,n,i):
        return word(n,i,self.origin,self.shift,self.width)^dict(self.masks).get(i%n,0)

class Gram:
    def __init__(self,n,start,length,method=dp):
        if not(n>=3 and 0<=start<n and 0<=length<=n):raise ValueError('invalid arc')
        self.n,self.start,self.length,self.method=n,start,length,method
        self.cache={};self.calls=0;self.hits=0
    def inner(self,a,b):
        n,z,L=self.n,self.start,self.length
        a.validate(n);b.validate(n)
        # Translation and reflection invariance for entire cycle only.
        if L==n:
            k=(b.origin-a.origin)%n;k=min(k,n-k)
            x,y=sorted(((a.shift,a.width),(b.shift,b.width)))
            key=(k,x,y);args=(n,0,n,0,k,x[0],y[0],x[1],y[1])
        else:
            x,y=sorted(((a.origin,a.shift,a.width),(b.origin,b.shift,b.width)))
            key=(x,y);args=(n,z,L,x[0],y[0],x[1],y[1],x[2],y[2])
        if key not in self.cache:
            self.cache[key]=arc(*args,method=self.method);self.calls+=1
        else:self.hits+=1
        v=self.cache[key];A,B=dict(a.masks),dict(b.masks)
        for i in A.keys()|B.keys():
            if (i-z)%n<L:
                x=word(n,i,a.origin,a.shift,a.width);y=word(n,i,b.origin,b.shift,b.width)
                v+=(x^A.get(i,0))*(y^B.get(i,0))-x*y
        return v
    def matrix(self,fields):
        m=len(fields);K=[[0]*m for _ in fields]
        for i,a in enumerate(fields):
            for j in range(i+1):K[i][j]=K[j][i]=self.inner(a,fields[j])
        return K

def dot(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def matvec(K,x):return [dot(row,x) for row in K]
def norm2(K,x):return dot(x,matvec(K,x))
def distance2(K,i,j):return K[i][i]+K[j][j]-2*K[i][j]
def cosine_squared(K,i,j):
    d=K[i][i]*K[j][j]
    if not d: raise ValueError('zero norm')
    return Q(K[i][j]**2,d)

def ldl(K):
    """Exact PSD certificate, with zero pivots allowed only on zero residual columns."""
    m=len(K);assert all(len(row)==m for row in K) and all(K[i][j]==K[j][i] for i in range(m) for j in range(m))
    L=[[Q(int(i==j)) for j in range(m)] for i in range(m)];D=[]
    for j in range(m):
        d=Q(K[j][j])-sum(L[j][k]**2*D[k] for k in range(j));assert d>=0,'not PSD';D.append(d)
        for i in range(j+1,m):
            z=Q(K[i][j])-sum(L[i][k]*L[j][k]*D[k] for k in range(j))
            if d:L[i][j]=z/d
            else:assert z==0,'nonzero residual with zero pivot'
    return L,D

def solve(K,b):
    L,D=ldl(K);m=len(D);y=[]
    for i in range(m):y.append(Q(b[i])-sum(L[i][j]*y[j] for j in range(i)))
    z=[]
    for d,v in zip(D,y):
        if d:z.append(v/d)
        else:assert v==0,'inconsistent system';z.append(Q(0))
    x=[Q(0)]*m
    for i in reversed(range(m)):x[i]=z[i]-sum(L[j][i]*x[j] for j in range(i+1,m))
    assert matvec(K,x)==list(b)
    return x

def project(K,b,yy):
    """Projection on dictionary span; returns coefficients and exact squared error."""
    c=solve(K,b);err=Q(yy)-dot(c,b);assert err>=0
    return c,err
