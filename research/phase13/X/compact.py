"""Reversible Mersenne adder: reuse X as propagate, sum and folded word.
The input domain for the oracle is X<p, Y<=p; external add requires both <p.
"""
from reference_circuit import Builder
from collections import Counter
class Compact(Builder):
    def oracle(self):
        w=self.w
        # X ^= Y: propagate bits.
        for i in range(w):self.cx(w+i,i)
        carries=[]
        for i in range(w):
            c=self.alloc();self.cx(w+i,c);self.ccx(w+i,i,c)
            if i:self.ccx(i,carries[-1],c)
            carries.append(c)
        # X now becomes ordinary low sum; carry-out retained.
        for i in range(1,w):self.cx(carries[i-1],i)
        chain=[carries[-1]]
        for i in range(w-1):chain.append(self.and_(i,chain[-1]))
        # Fold carry into low word; every increment carry was computed first.
        for i in range(w):self.cx(chain[i],i)
        allones=0
        for i in range(1,w):allones=self.and_(allones,i)
        compute=self.g[:]
        for i in range(w):self.cx(i,2*w+i);self.cx(allones,2*w+i)
        self.g.extend(reversed(compute))

def compile_add(w):
    assert w>=2
    b=Compact(w);b.oracle();oracle=b.g[:];g=oracle[:]
    for i in range(w):g.extend(((1,i,2*w+i,0),(1,2*w+i,i,0),(1,i,2*w+i,0)))
    flip=[(0,w+i,0,0) for i in range(w)]
    g+=flip+oracle+flip
    assert b.next==6*w-2
    return b.next,g

def counts(w):
    n,g=compile_add(w);c=Counter(x[0] for x in g);f=c[0]+c[1]+3*c[2]
    assert f==73*w-40
    return dict(width=w,logical_wires=n,clean_scratch_bits=n-2*w,NOT=c[0],CNOT=c[1],Toffoli=c[2],logical_gate_count=len(g),fredkin_gate_count=f)

def write(w,path):
    n,g=compile_add(w)
    with open(path,'w') as f:
        f.write(f'{w} {n} {len(g)}\n')
        for a in g:f.write(' '.join(map(str,a))+'\n')
