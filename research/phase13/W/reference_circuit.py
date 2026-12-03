"""Clean reversible Mersenne addition compiler. All gates self-inverse.
Logical op: X(t), CNOT(a,t), Toffoli(a,b,t). Inputs canonical residues.
"""
from pathlib import Path
from collections import Counter

class Builder:
    def __init__(self,w):self.w=w; self.next=3*w;self.g=[]
    def alloc(self):i=self.next;self.next+=1;return i
    def x(self,t):self.g.append((0,t,0,0))
    def cx(self,a,t):assert a!=t;self.g.append((1,a,t,0))
    def ccx(self,a,b,t):assert len({a,b,t})==3;self.g.append((2,a,b,t))
    def xor(self,a,b):
        t=self.alloc();self.cx(a,t);self.cx(b,t);return t
    def and_(self,a,b):
        t=self.alloc();self.ccx(a,b,t);return t
    def sum_bits(self):
        w=self.w; carry=self.alloc(); low=[]
        for i in range(w):
            u=self.xor(i,w+i); low.append(self.xor(u,carry))
            new=self.alloc();self.ccx(i,w+i,new);self.ccx(u,carry,new);carry=new
        # Fold high carry (2^w == 1 mod p). No overflow on valid inputs.
        folded=[]
        for s in low:
            folded.append(self.xor(s,carry));carry=self.and_(s,carry)
        # p encodes zero; canonicalize to zero. If all ones, XOR all bits by 1.
        ones=folded[0]
        for s in folded[1:]:ones=self.and_(ones,s)
        for i,s in enumerate(folded):self.cx(s,2*w+i);self.cx(ones,2*w+i)
        # Output copies must not be undone; all work does get undone.
        copy=2*w;compute=self.g[:-copy]; self.g.extend(reversed(compute))

def compile_add(w):
    assert w>=2
    b=Builder(w);b.sum_bits();oracle=b.g[:]
    # X,Y,Z -> X,Y,Z XOR (X+Y mod p), work restored.
    # Start Z=0. Swap X/Z, then XOR (new X - Y mod p) into old-X register.
    g=oracle[:]
    for i in range(w):g.extend(((1,i,2*w+i,0),(1,2*w+i,i,0),(1,i,2*w+i,0)))
    flip=[(0,w+i,0,0) for i in range(w)]
    g+=flip+oracle+flip
    return b.next,g

def counts(w):
    n,g=compile_add(w);c=Counter(x[0] for x in g)
    return {'width':w,'logical_wires':n,'scratch_bits_excluding_two_inputs':n-2*w,'NOT':c[0],'CNOT':c[1],'Toffoli':c[2],'logical_gate_count':len(g),'fredkin_gate_count':c[0]+c[1]+3*c[2]}

def write(w,path):
    n,g=compile_add(w)
    with open(path,'w') as f:
        f.write(f'{w} {n} {len(g)}\n')
        for a in g:f.write(' '.join(map(str,a))+'\n')

if __name__=='__main__':
    import sys,json
    w=int(sys.argv[1]);write(w,sys.argv[2]);print(json.dumps(counts(w)))
