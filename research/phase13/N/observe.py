"""Exact polynomial observations and streaming finite-field syndrome sketch."""
from math import comb, gcd
from collections import defaultdict
from pathlib import Path
import subprocess
N=3214875667906916125641509632201046058228737366015061217983983920246877929326519894576899925573182793842871050828019790428585302081399091596950210288136868939054086328158462417873968828550257355242766283808100139079401257180153144961045400908125384474167700862815788747696603992256423593384464606037041453619875976950740622387267774436549226661157803552111719602088095165706375543040
P=(1<<1279)-1
Q=1<<1236
M=1<<32

def field(n,q,a,i,mod=M):
    x=(i-a)%n;return (min(x,n-x)//q)%mod

def powersums(n,d,p):
    """All sums of x^j, x=0..n-1; O(d^2) field operations."""
    assert d+1<p
    res=[]; np=1
    for j in range(d+1):
        np=np*n%p
        res.append((np-sum(comb(j+1,t)*res[t] for t in range(j))) * pow(j+1,-1,p)%p)
    return res

def apmom(start,step,count,d,p):
    ss=powersums(count,d,p);a=[1];b=[1]
    for _ in range(d):a.append(a[-1]*start%p);b.append(b[-1]*step%p)
    return [sum(comb(j,t)*a[j-t]*b[t]*ss[t] for t in range(j+1))%p for j in range(d+1)]

def wrapped_ap(n,start,step,count):
    """Split one signed AP of span < n into at most two canonical APs."""
    if not count:return []
    start%=n
    assert abs(step)*(count-1)<n
    if step>0:k=min(count,(n-1-start)//step+1)
    elif step<0:k=min(count,start//(-step)+1)
    else:k=count
    return [(start,step,k)]+ ( [((start+k*step)%n,step,count-k)] if k<count else [] )

def raw_moments(n,q,a,d,p=P,mod=M):
    """sum_i f(i-a)*i^j mod p, j<=d; handles wrapped quantized words."""
    assert n>=3 and q>0 and n<p and d+2<p
    a%=n;m=n//(2*q);t=m//mod
    # Cyclic first difference jump moments J_l = sum (Df)(r) r^l.
    jumps=[0]*(d+2)
    for w,step,count in ((1,q,m),(-mod,q*mod,t)):
        for sign,start,st in ((w,a+step,step),(-w,a+1-step,-step)):
            for x,dx,k in wrapped_ap(n,start,st,count):
                z=apmom(x,dx,k,d+1,p)
                jumps=[(u+sign*v)%p for u,v in zip(jumps,z)]
    assert jumps[0]==0
    # S_j(X) polynomial, from telescoping (X+1)^(j+1)-X^(j+1).
    polys=[];result=[];ss=powersums(n,d,p);v=field(n,q,a,n-1,mod)
    for j in range(d+1):
        c=[0]*(j+2);c[-1]=1
        for k in range(j):
            for l,z in enumerate(polys[k]):c[l]=(c[l]-comb(j+1,k)*z)%p
        inv=pow(j+1,-1,p);c=[x*inv%p for x in c];polys.append(c)
        result.append((v*ss[j]-sum(x*z for x,z in zip(c,jumps)))%p)
    return result

def add_atom(state,x,w,p):
    z=w%p
    for j in range(len(state)):
        state[j]=(state[j]+z)%p;z=z*x%p

class Observer:
    """Write-coupled linear sketch. No sparse coefficient map or write log."""
    def __init__(self,n=N,q=Q,k=12,p=P,mode='geometric'):
        assert n%2==0 and n<p and 0<n//(2*q)<M and mode in ('geometric','direct')
        self.n,self.q,self.k,self.p,self.mode=n,q,k,p,mode
        self.A=n//(2*q)*q;self.B=1-(n//(2*q)+1)*q
        self.state=[0]*((8 if mode=='geometric' else 2)*k)
    def update(self,a,w):
        assert isinstance(a,int) and isinstance(w,int) and 0<=a<self.n
        if self.mode=='direct':add_atom(self.state,a,w,self.p)
        else:
            for shift,sign in ((0,1),(self.A,-1),(self.B,-1),(self.A+self.B,1)):
                add_atom(self.state,(a+self.q+shift)%self.n,w*sign,self.p)
    def update_raw(self,i,w):
        """Observe a raw point change y(i)+=w, without knowing any coefficient."""
        assert self.mode=='geometric' and isinstance(w,int) and 0<=i<self.n
        for shift,sign in ((0,1),(1,-1),(self.q,-1),(self.q+1,1)):
            add_atom(self.state,(i+shift)%self.n,w*sign,self.p)
    def snapshot(self):return tuple(self.state)

def bm(seq,p):
    C=[1];B=[1];L=0;m=1;b=1
    for n,v in enumerate(seq):
        d=(v+sum(C[i]*seq[n-i] for i in range(1,L+1)))%p
        if not d:m+=1;continue
        old=C[:];f=d*pow(b,-1,p)%p
        C += [0]*max(0,len(B)+m-len(C))
        for j,x in enumerate(B):C[j+m]=(C[j+m]-f*x)%p
        if 2*L<=n:L=n+1-L;B=old;b=d;m=1
        else:m+=1
    return C[:L+1]

def ev(a,x,p):
    v=0
    for c in a:v=(v*x+c)%p
    return v

def roots(a,p,n):
    if len(a)==1:return []
    if len(a)==2:r=[(-a[1])%p]
    else:
        exe=Path(__file__).with_name('roots')
        r=list(map(int,subprocess.check_output([str(exe)],input=(' '.join(map(str,[p,len(a)-1]+a))+'\n').encode(),timeout=120).split()))
    assert len(r)==len(a)-1 and len(set(r))==len(r) and all(0<=x<n and ev(a,x,p)==0 for x in r)
    return sorted(r)

def decode_atoms(state,p,n,budget):
    a=bm(state,p);s=len(a)-1
    assert s<=budget
    xs=roots(a,p,n);out={}
    for x in xs:
        q=[1]
        for v in a[1:-1]:q.append((v+x*q[-1])%p)
        w=sum(v*state[s-1-j] for j,v in enumerate(q))*pow(ev(q,x,p),-1,p)%p
        assert w
        out[x]=w
    check=[0]*len(state)
    for x,w in out.items():add_atom(check,x,w,p)
    assert tuple(check)==tuple(state)
    return out

def difference(n,step,vec,p):
    out=defaultdict(int)
    for i,v in vec.items():out[i]=(out[i]+v)%p;j=(i+step)%n;out[j]=(out[j]-v)%p
    return {i:v for i,v in out.items() if v}

def integrate(n,step,rhs,budget,p):
    d=gcd(n,step);L=n//d;assert 2*budget<L
    inv=pow(step//d,-1,L);groups=defaultdict(dict);out={}
    for i,w in rhs.items():r=i%d;groups[r][((i-r)//d*inv)%L]=w
    for r,evs in groups.items():
        assert sum(evs.values())%p==0
        pos=sorted(evs);v=0;pieces=[];weights=defaultdict(int)
        for j,x in enumerate(pos):
            v=(v+evs[x])%p;end=pos[j+1] if j+1<len(pos) else pos[0]+L
            pieces.append((x,end,v));weights[v]+=end-x
        zero=max(weights,key=weights.get);assert 2*weights[zero]>L and len(out)+L-weights[zero]<=budget
        for a,b,v in pieces:
            if v!=zero:
                for j in range(a,b):out[(r+j*step)%n]=(v-zero)%p
    assert difference(n,step,out,p)==rhs
    return out

def decode(n,q,k,p,mode,state,bound):
    assert len(state)==(8 if mode=='geometric' else 2)*k and 0<=bound<p//2
    if mode=='geometric':
        A=n//(2*q)*q;B=1-(n//(2*q)+1)*q
        assert 4*k<n//gcd(n,A) and 2*k<n//gcd(n,B)
        h=decode_atoms(state,p,n,4*k)
        u=integrate(n,A,{(i-q)%n:v for i,v in h.items()},2*k,p)
        c=integrate(n,B,u,k,p)
    else:c=decode_atoms(state,p,n,k)
    out={i:(v if v<=p//2 else v-p) for i,v in c.items()}
    assert all(0<abs(v)<=bound for v in out.values())
    return out
