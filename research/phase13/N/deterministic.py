"""Cut-free 2k finite-field weighted moments. Exact dual weights via Euclidean sums."""
from math import gcd,comb
from functools import lru_cache
from pathlib import Path
import subprocess
from observe import N,P,Q,M,add_atom,decode_atoms,powersums

@lru_cache(maxsize=32)
def power_polys(d,p):
    # S_i(X)=sum_{x<X}x^i, coefficients ascending.
    out=[]
    for i in range(d+1):
        a=[0]*(i+2);a[-1]=1
        for j in range(i):
            for t,v in enumerate(out[j]):a[t]-=comb(i+1,j)*v
        out.append(tuple(v*pow(i+1,-1,p)%p for v in a))
    return tuple(out)

def floor_weighted(n,a,b,m,d,p):
    """Return sum x^i floor((a*x+b)/m), 0<=i<d, mod p.
    Stack of Euclidean transpositions; compute all mixed moments of total degree <=d.
    """
    assert n>=0 and m>0 and d+1<p
    poly=power_polys(d,p);stack=[]
    while True:
        A,a=divmod(a,m);B,b=divmod(b,m)
        h=(a*(n-1)+b)//m if n else 0
        stack.append((n,A%p,B%p,h))
        if not h:break
        n,a,b,m=h,m,m-b+a-1,a
    child=None
    while stack:
        n,A,B,h=stack.pop();ss=powersums(n,d,p);hh=h%p
        F=[[0]*(d-i+1) for i in range(d+1)]
        for i in range(d+1):F[i][0]=ss[i]
        if h:
            for i in range(d):
                for j in range(1,d-i+1):
                    z=sum(comb(j,t)*v*child[t][ell] for t in range(j) for ell,v in enumerate(poly[i]) if v)
                    F[i][j]=(pow(hh,j,p)*ss[i]-z)%p
        if A or B:
            # Restore y = y_reduced+A*x+B, one affine term at a time.
            for i in range(d+1):
                for j in range(d-i,-1,-1):
                    F[i][j]=sum(comb(j,t)*pow(A,j-t,p)*F[i+j-t][t] for t in range(j+1))%p
            for i in range(d+1):
                for j in range(d-i,-1,-1):
                    F[i][j]=sum(comb(j,t)*pow(B,j-t,p)*F[i][t] for t in range(j+1))%p
        child=F
    return [child[i][1] for i in range(d)]

def restricted_powers(n,a,b,m,cut,d,p):
    """Sum x^j where (a*x+b)%m < cut, 0<=x<n, j<d."""
    s=powersums(n,d-1,p)
    if cut==m:return s
    if not cut:return [0]*d
    lo=floor_weighted(n,a,b,m,d,p);hi=floor_weighted(n,a,b+m-cut,m,d,p)
    return [(x+y-z)%p for x,y,z in zip(s,lo,hi)]

def affine_powers(start,step,count,d,p):
    ss=powersums(count,d-1,p)
    return [sum(comb(j,l)*pow(start,j-l,p)*pow(step,l,p)*ss[l] for l in range(j+1))%p for j in range(d)]

def fast_restricted(n,a,b,m,cut,d,p):
    exe=Path(__file__).with_name('floor')
    if d<=32 and m.bit_length()>64 and exe.exists():
        return list(map(int,subprocess.check_output([str(exe)],input=(' '.join(map(str,(p,d,n,a,b,m,cut)))+'\n').encode(),timeout=60).split()))
    return restricted_powers(n,a,b,m,cut,d,p)

class Deterministic:
    """2k residues; no coefficient map, cut, or update history. Bound on values < p/2."""
    def __init__(self,n=N,q=Q,k=1,p=P):
        assert isinstance(k,int) and k>=1
        self.n,self.q,self.k,self.p=n,q,k,p;self.d=2*k;self.R=self.d+1
        m=n//(2*q);assert n%2==0 and 0<m<M and n<p and self.d+1<p
        self.A=m*q;self.B=1-(m+1)*q;self.g=gcd(n,self.B);self.K=n//self.g
        self.h=gcd(n,self.A)//self.g;assert self.h*self.g==gcd(n,self.A)
        self.L=self.K//self.h;assert self.L>=self.R and 2*self.R-1<p
        self.bi=pow(self.B//self.g,-1,self.K);aa=(self.A//self.g*self.bi)%self.K
        assert aa%self.h==0;self.ai=pow(aa//self.h,-1,self.L)
        # Merge short remainder into final block. All blocks have >=2k+1 nodes.
        self.blocks=self.L//self.R-1;self.tail=self.blocks*self.R;self.tail_len=self.L-self.tail
        self.state=[0]*self.d
    def coords(self,i):
        i%=self.n;r=i%self.g;j=((i-r)//self.g*self.bi)%self.K;t,c=divmod(j,self.h)
        return r,t,c
    def address(self,x):
        r,j=divmod(x,self.K);return (r+self.B*j)%self.n
    def weight(self,t):
        if t<self.tail:v=t%self.R;size=self.R
        else:v=t-self.tail;size=self.tail_len
        return (-1)**v*comb(size-1,v)
    def update(self,i,w):
        r,t,c=self.coords(i);add_atom(self.state,r*self.K+self.h*t+c,w*self.weight(t),self.p)
    def eta(self,r,t,c):
        """B-adjoint antiderivative, negative prefix (all completed blocks cancel)."""
        p,d=self.p,self.d;start=t-t%self.R if t<self.tail else self.tail
        z=[0]*d
        for v in range(start,t+1):
            count=self.h if v<t else c;w=self.weight(v)
            vals=affine_powers(r*self.K+self.h*v,1,count,d,p)
            for j in range(d):z[j]=(z[j]-w*vals[j])%p
        return z
    def eta_poly(self,r,c,v):
        """Eta at t=R*z+v in a regular block; row j polynomial degree <=j in z."""
        p,d=self.p,self.d;row=self.eta(r,v,c); # eta(r,v,c) uses regular first block if blocks>0
        step=self.h*self.R
        return [[comb(j,l)*pow(step,l,p)*row[j-l]%p for l in range(j+1)] for j in range(d)]
    def psi(self,i):
        """Dual weight: D_A^* D_B^* psi_j = weight(t)*x^j.
        Sum eta along A orbit, subtract mean. Modular AP sums, never enumerate L.
        """
        r,t,c=self.coords(i);J=t*self.ai%self.L;p,d=self.p,self.d
        part=[0]*d;total=[0]*d
        if self.blocks:
            allpow=powersums(self.blocks,d-1,p)
            for v in range(self.R):
                pp=fast_restricted(self.blocks,self.R*self.ai,v*self.ai,self.L,J,d,p)
                for j,coeff in enumerate(self.eta_poly(r,c,v)):
                    part[j]=(part[j]+sum(x*y for x,y in zip(coeff,pp)))%p
                    total[j]=(total[j]+sum(x*y for x,y in zip(coeff,allpow)))%p
        for v in range(self.tail,self.L):
            e=self.eta(r,v,c);use=(v*self.ai%self.L)<J
            for j,x in enumerate(e):
                total[j]=(total[j]+x)%p
                if use:part[j]=(part[j]+x)%p
        inv=pow(self.L,-1,p)
        return [(J*tt*inv-pp)%p for tt,pp in zip(total,part)]
    def update_raw(self,i,w):
        for shift,sgn in ((-self.q,1),(1-self.q,-1),(0,-1),(1,1)):
            for j,v in enumerate(self.psi(i+shift)):self.state[j]=(self.state[j]+sgn*w*v)%self.p
    def snapshot(self):return tuple(self.state)
    def recover(self,bound):
        atoms=decode_atoms(self.state,self.p,self.n,self.k);out={}
        for x,v in atoms.items():
            i=self.address(x);_,t,_=self.coords(i);w=v*pow(self.weight(t),-1,self.p)%self.p
            w=w if w<=self.p//2 else w-self.p
            if not 0<abs(w)<=bound:raise ValueError('weight bound')
            out[i]=w
        return out
