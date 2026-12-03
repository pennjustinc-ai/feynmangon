"""Reversible chart and moment-weight generator. Templates contain only public constants."""
from pathlib import Path
from math import comb
from deterministic import Deterministic
import compact
class B:
    def __init__(self,n):self.next=n;self.g=[]
    def alloc(self,n=1):r=self.next;self.next+=n;return r if n==1 else list(range(r,r+n))
    def x(self,t):self.g.append((0,t,0,0))
    def cx(self,a,t):assert a!=t;self.g.append((1,a,t,0))
    def ccx(self,a,b,t):assert len({a,b,t})==3;self.g.append((2,a,b,t))
    def xor(self,a,b):
        r=self.alloc();self.cx(a,r);self.cx(b,r);return r
    def and_(self,a,b):
        r=self.alloc();self.ccx(a,b,r);return r
    def copy(self,x,y):
        for a,b in zip(x,y):self.cx(a,b)
    def save(self,path,w):
        with open(path,'w') as f:
            f.write(f'{w} {self.next} {len(self.g)}\n');f.writelines(' '.join(map(str,g))+'\n' for g in self.g)

def add_bits(b,x,y,carry):
    """New low sum bits and carry. All inputs preserved."""
    z=[]
    for a,c in zip(x,y):
        t=b.xor(a,c);z.append(b.xor(t,carry));new=b.and_(a,c);b.ccx(t,carry,new);carry=new
    return z,carry

def const_bits(b,x,c,flag):
    """x plus c*flag (binary low word) and carry. No flag mutation."""
    carry=b.alloc();z=[]
    for j,a in enumerate(x):
        if c>>j&1:
            t=b.xor(a,flag);s=b.xor(t,carry);new=b.and_(a,flag);b.ccx(t,carry,new)
        else:
            s=b.xor(a,carry);new=b.and_(a,carry)
        z.append(s);carry=new
    return z,carry

def mod_oracle(w,mod,sub=False):
    """(X,Y,Z) -> (X,Y,Z xor (X +/- Y mod mod)), canonical X,Y."""
    b=B(3*w);x=list(range(w));y=list(range(w,2*w));z=list(range(2*w,3*w))
    c=b.alloc()
    if sub:
        b.x(c)
        for a in y:b.x(a)
    s,carry=add_bits(b,x,y,c)
    if sub:
        flag=b.alloc();b.x(flag);b.cx(carry,flag);v,_=const_bits(b,s,mod,flag)
    else:
        one=b.alloc();b.x(one);_,cmp=const_bits(b,s,(1<<w)-mod,one)
        flag=b.xor(carry,cmp);v,_=const_bits(b,s,(1<<w)-mod,flag)
    pre=b.g[:];b.copy(v,z);b.g+=list(reversed(pre));return b

def mod_add(w,mod):
    a=mod_oracle(w,mod);s=mod_oracle(w,mod,True);b=B(max(a.next,s.next));b.g=a.g[:]
    for i in range(w):b.g.extend(((1,i,2*w+i,0),(1,2*w+i,i,0),(1,i,2*w+i,0)))
    b.g+=s.g;return b

def dfa(b,inputs,d):
    """Read-only binary division by public d, one-hot state history. Return quotient scratch and final one-hot remainder."""
    prev=b.alloc(d);b.x(prev[0]);q=[]
    for x in reversed(inputs):
        nxt=b.alloc(d);qq=b.alloc();q.append(qq)
        b.x(x)
        for r in range(d):
            v=2*r;b.ccx(prev[r],x,nxt[v%d]);
            if v>=d:b.ccx(prev[r],x,qq)
        b.x(x)
        for r in range(d):
            v=2*r+1;b.ccx(prev[r],x,nxt[v%d]);
            if v>=d:b.ccx(prev[r],x,qq)
        prev=nxt
    return list(reversed(q)),prev

def divide(w,d):
    rb=(d-1).bit_length();b=B(2*w+rb);q,r=dfa(b,list(range(w)),d);pre=b.g[:]
    b.copy(q,range(w,2*w))
    for v,flag in enumerate(r):
        for j in range(rb):
            if v>>j&1:b.cx(flag,2*w+j)
    b.g+=list(reversed(pre));return b

def equality_xor(b,inputs,value,out,mask):
    """XOR public mask into output if inputs equal public value."""
    if not mask:return
    if not inputs:
        if not value:
            for j,t in enumerate(out):
                if mask>>j&1:b.x(t)
        return
    start=len(b.g)
    for j,a in enumerate(inputs):
        if not value>>j&1:b.x(a)
    flag=inputs[0]
    for a in inputs[1:]:flag=b.and_(flag,a)
    pre=b.g[start:]
    for j,t in enumerate(out):
        if mask>>j&1:b.cx(flag,t)
    b.g+=list(reversed(pre))

def weight_template(t,w):
    kb=t.K.bit_length();hb=t.h.bit_length()-1;assert 1<<hb==t.h
    b=B(kb+w);inp=list(range(hb,kb));out=list(range(kb,kb+w));_,r=dfa(b,inp,t.R);pre=b.g[:]
    for v,f in enumerate(r):
        val=((-1)**v*comb(t.R-1,v))%t.p
        for j,a in enumerate(out):
            if val>>j&1:b.cx(f,a)
    b.g+=list(reversed(pre))
    for v in range(t.tail_len):
        regular=((-1)**(v%t.R)*comb(t.R-1,v%t.R))%t.p
        tail=((-1)**v*comb(t.tail_len-1,v))%t.p
        equality_xor(b,inp,t.tail+v,out,regular^tail)
    return b

def compile_all(path,n,q,k,p):
    path=Path(path);path.mkdir(exist_ok=True);t=Deterministic(n,q,k,p);w=p.bit_length();nb=n.bit_length();kb=t.K.bit_length();rb=(t.g-1).bit_length()
    assert p==(1<<w)-1 and t.g>=2
    div=divide(nb,t.g);div.save(path/'div.txt',nb)
    ma=mod_add(kb,t.K);ma.save(path/'chartadd.txt',kb)
    wt=weight_template(t,w);wt.save(path/'weight.txt',kb)
    compact.write(w,path/'mersenne.txt')
    (path/'params.txt').write_text(' '.join(map(str,(n,p,k,t.g,t.K,t.bi,nb,kb,rb,w)))+'\n')
    return t
