"""Independent gate-level feasibility test; not the Aquarius runtime.
Uses the same truth table as Aquarius engine/src/reversible.ts cswap.
No physical-energy or independent memory capacity claim is made.
"""
import random
N = 3214875667906916125641509632201046058228737366015061217983983920246877929326519894576899925573182793842871050828019790428585302081399091596950210288136868939054086328158462417873968828550257355242766283808100139079401257180153144961045400908125384474167700862815788747696603992256423593384464606037041453619875976950740622387267774436549226661157803552111719602088095165706375543040
W = N.bit_length()

# Each logical bit has two rails: bit and complement. The one fixed
# control and one temporary zero rail are retained throughout.
class Machine:
    def __init__(self, x):
        self.s = [0, 1] + [b for i in range(W) for b in ((x >> i)&1, 1-((x >> i)&1))] + [b for _ in range(W) for b in (0,1)]
        self.gates = 0
    def wire(self,i): return 2+2*i
    def anc(self,i): return 2+2*W+2*i
    def cswap(self,c,a,b):
        assert len({c,a,b}) == 3
        # Aquarius Fredkin truth table, applied to indexed rails.
        if self.s[c]: self.s[a],self.s[b]=self.s[b],self.s[a]
        self.gates+=1
    def flip(self,t,c=1): self.cswap(c,t,t+1)
    def and_xor(self,a,b,t):
        # Toggle dual-rail target by a AND b, clean temporary zero rail.
        self.cswap(a,b,0); self.flip(t,0); self.cswap(a,b,0)
    def prefix(self,controls,target):
        if not controls: self.flip(target); return
        if len(controls)==1: self.flip(target,controls[0]); return
        p=controls[0]
        for i,b in enumerate(controls[1:]):
            q=self.anc(i); self.and_xor(p,b,q); p=q
        self.flip(target,p)
        for i in reversed(range(len(controls)-1)):
            p=controls[0] if i==0 else self.anc(i-1)
            self.and_xor(p,controls[i+1],self.anc(i))
    def increment(self,negative=False):
        # For decrement use zero-prefix controls. Compute prefix before
        # altering low bits; uncompute each before changing its inputs.
        offset=int(negative)
        p=self.wire(0)+offset
        for i in range(2,W):
            q=self.anc(i-2); self.and_xor(p,self.wire(i-1)+offset,q); p=q
        for i in range(W-1,1,-1):
            self.flip(self.wire(i),self.anc(i-2))
            p=self.wire(0)+offset if i==2 else self.anc(i-3)
            self.and_xor(p,self.wire(i-1)+offset,self.anc(i-2))
        self.flip(self.wire(1),self.wire(0)+offset)
        self.flip(self.wire(0))
    def transpose_zero_N(self):
        # Conjugate N to a one-bit vector, swap 0 and that vector,
        # then undo the conjugation. Exact on the entire binary space.
        pivot=(N & -N).bit_length()-1
        others=[i for i in range(W) if i!=pivot and (N>>i)&1]
        for i in others: self.flip(self.wire(i),self.wire(pivot))
        self.prefix([self.wire(i)+1 for i in range(W) if i!=pivot],self.wire(pivot))
        for i in reversed(others): self.flip(self.wire(i),self.wire(pivot))
    def step(self): self.increment(); self.transpose_zero_N()
    def back(self): self.transpose_zero_N(); self.increment(negative=True)
    def read(self):
        assert self.s[:2]==[0,1]
        assert all(self.s[i]+self.s[i+1]==1 for i in range(2,len(self.s),2))
        assert self.s[2+2*W:]==[0,1]*W
        return sum(self.s[self.wire(i)]<<i for i in range(W))

def test():
    rng=random.Random(20261202)
    vals=[0,1,2,N-2,N-1,N,N+1,(1<<W)-2,(1<<W)-1]+[rng.randrange(N) for _ in range(100)] + [rng.randrange(N,1<<W) for _ in range(100)]
    for x in vals:
        m=Machine(x); initial=m.s[:]; m.step(); y=m.read()
        expected=(x+1)%(1<<W)
        expected=N if expected==0 else 0 if expected==N else expected
        assert y==expected
        if x<N: assert y==(x+1)%N
        gates=m.gates; m.back(); assert m.read()==x and m.s==initial
        assert m.gates==2*gates
    print(f'{len(vals)} forward/inverse tests passed; {W} address bits; {len(str(N))} decimal digits; {len(m.s)} binary rails (including clean work rails); {gates} Fredkin gates per step; {2*gates} per round trip.')
    print('All work rails restored; valid range wraps N-1 to 0; invalid states also reverse exactly.')
if __name__=='__main__': test()
