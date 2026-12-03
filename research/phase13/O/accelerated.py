"""Phase 13O: same deterministic sketch, shared Euclidean sums and raw-update batching."""
from deterministic import Deterministic, floor_weighted, restricted_powers, powersums, comb
from pathlib import Path
from collections import defaultdict
import subprocess


def batch_floor(p,d,jobs):
    jobs=list(jobs)
    if not jobs:return []
    exe=Path(__file__).with_name('floor_fast')
    if d<=32 and exe.exists():
        payload=' '.join(map(str,(p,d)))+'\n'+'\n'.join(' '.join(map(str,job)) for job in jobs)+'\n'
        out=list(map(int,subprocess.check_output([str(exe)],input=payload.encode(),timeout=180).split()))
        assert len(out)==len(jobs)*d
        return [out[i:i+d] for i in range(0,len(out),d)]
    return [floor_weighted(n,a,b,m,d,p) if mode else restricted_powers(n,a,b,m,cut,d,p) for mode,n,a,b,m,cut in jobs]


def translate(rows,shift,p):
    # sum w*(x+shift)^j = binomial transform of sum w*x^j
    d=len(rows);s=[1]*d
    for i in range(1,d):s[i]=s[i-1]*shift%p
    return [sum(comb(j,l)*s[j-l]*rows[l] for l in range(j+1))%p for j in range(d)]

class Accelerated(Deterministic):
    """Public precomputation contains no write-derived values. State remains 2k residues."""
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self._all=powersums(self.blocks,self.d-1,self.p)
        self._bases=[]
        if self.blocks:
            lows=batch_floor(self.p,self.d,[(1,self.blocks,self.R*self.ai,v*self.ai,self.L,0) for v in range(self.R)])
            self._bases=[[(x+y)%self.p for x,y in zip(self._all,lo)] for lo in lows]
        # fixed geometry coefficients: no raw inputs are stored between calls
    def psi_zero(self,t,c):
        J=t*self.ai%self.L;p,d=self.p,self.d
        if not J:return [0]*d
        part=[0]*d;total=[0]*d
        if self.blocks:
            hi=batch_floor(p,d,[(1,self.blocks,self.R*self.ai,v*self.ai+self.L-J,self.L,0) for v in range(self.R)])
            for v in range(self.R):
                pp=[(x-y)%p for x,y in zip(self._bases[v],hi[v])]
                for j,co in enumerate(self.eta_poly(0,c,v)):
                    part[j]=(part[j]+sum(x*y for x,y in zip(co,pp)))%p
                    total[j]=(total[j]+sum(x*y for x,y in zip(co,self._all)))%p
        for v in range(self.tail,self.L):
            e=self.eta(0,v,c);use=(v*self.ai%self.L)<J
            for j,x in enumerate(e):
                total[j]=(total[j]+x)%p
                if use:part[j]=(part[j]+x)%p
        factor=J*pow(self.L,-1,p)%p
        return [(factor*tt-pp)%p for tt,pp in zip(total,part)]
    def psi(self,i):
        r,t,c=self.coords(i)
        return translate(self.psi_zero(t,c),r*self.K,self.p)
    def update_raw(self,i,w):
        self._apply_raw([(i,w)])
    def _apply_raw(self,events):
        # Group all terms by (t,c) and combine their public translation factors.
        # Temporary groups erased on return; no persistent coefficient or raw event history.
        terms=defaultdict(lambda:defaultdict(int))
        for i,w in events:
            for shift,sgn in ((-self.q,1),(1-self.q,-1),(0,-1),(1,1)):
                r,t,c=self.coords(i+shift);terms[t,c][r]+=sgn*w
        evaluated=0
        for (t,c),rs in terms.items():
            rs={r:w%self.p for r,w in rs.items() if w%self.p}
            if not rs:continue
            v=self.psi_zero(t,c);evaluated+=1
            for r,w in rs.items():
                row=translate(v,r*self.K,self.p)
                for j,x in enumerate(row):self.state[j]=(self.state[j]+w*x)%self.p
        return evaluated
    def update_raw_batch(self,events,recognize=True):
        """Detect exact translated D_A D_B impulses in a finite batch. Other terms use generic dual."""
        pending=defaultdict(int)
        for i,w in events:pending[i%self.n]+=w
        pending={i:w for i,w in pending.items() if w};found=0
        if recognize:
            for i in sorted(pending):
                w=pending.get(i,0)
                if not w:continue
                loc=[(i+j)%self.n for j in (0,self.A,self.B,self.A+self.B)]
                if len(set(loc))==4 and all(pending.get(a,0)==w*s for a,s in zip(loc,(1,-1,-1,1))):
                    for a in loc:del pending[a]
                    # D_A D_B delta = f*T^-q D_1 D_q delta.
                    for sh,sgn in ((-self.q,1),(1-self.q,-1),(0,-1),(1,1)):self.update((i+sh)%self.n,sgn*w)
                    found+=1
        count=self._apply_raw(pending.items())
        return dict(recognized_stencils=found,residual_raw_events=len(pending),generic_dual_evaluations=count)
