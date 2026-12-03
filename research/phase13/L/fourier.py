"""Fixed-point spectral observation, with interval-checked kernels and candidate check.
Requires mpmath. Numerical Prony is a candidate generator, not a guaranteed solver.
"""
from math import gcd
from mpmath import mp, iv
from observe import N,Q,M,field

class SpectralObserver:
    def __init__(self,n=N,q=Q,k=2,bound=100,variation=10**8,bits=None):
        self.n,self.q,self.k,self.bound,self.limit=n,q,k,bound,variation
        self.m,self.rem=divmod(n//2,q);self.A=self.m*q;self.B=1-(self.m+1)*q
        self.d=gcd(n,self.A);self.b=gcd(n,q)
        assert n%2==0 and 0<self.m<M and gcd(n,self.B)==5 and self.d==5*self.b
        assert 2*k-1<n//self.d and 0<bound and 0<=variation
        self.bits=bits or ((2*k+1)*n.bit_length()+64+variation.bit_length())
        self.scale=1<<self.bits
        # Sufficient separation certificate.  Two candidate deviations <= 4(V+kC)/scale.
        assert self.scale>4*(variation+k*bound)*(1<<((2*k-1)*n.bit_length()))
        self.width=self.bits+(k*bound+variation+1).bit_length()+2
        self.mod=1<<self.width
        self.state=[(0,0) for _ in range(2*k)];self.V=0
        self._prec()
        self._inv=[1/self._eigen(j) for j in range(2*k)]
    def _prec(self):
        mp.prec=self.bits+max(160,self.n.bit_length()+64);iv.prec=mp.prec
    def _z(self,a):
        a%=self.n
        if a>self.n//2:a-=self.n
        t=2*iv.pi*iv.mpf(a)/self.n
        return iv.mpc(iv.cos(t),iv.sin(t))
    def _diff(self,a):
        # Stable 1-exp(it) via 2 sin(t/2)^2 - i sin(t).
        a%=self.n
        if a>self.n//2:a-=self.n
        t=iv.pi*iv.mpf(a)/self.n
        s=iv.sin(t);return iv.mpc(2*s*s,-2*s*iv.cos(t))
    def _eigen(self,j):
        if not j:
            t,r=self.m,self.rem
            return iv.mpc(2*(self.q*t*(t-1)//2+(r+1)*t)-t,0)
        return self._z(j*self.q)*self._diff(j*self.A)*self._diff(j*self.B)/(self._diff(j)*self._diff(j*self.q))
    def _round(self,v):
        def one(x):
            u=x*self.scale
            # Pick integer at midpoint, require interval enclosure within 1 unit.
            a,b=mp.mpf(u.a),mp.mpf(u.b);r=int(mp.nint((a+b)/2))
            if not (u.a>=iv.mpf(r-1) and u.b<=iv.mpf(r+1)):
                raise ArithmeticError('kernel interval wider than fixed point tolerance')
            return r
        return one(v.real),one(v.imag)
    def kernel(self,i,raw):
        self._prec();assert 0<=i<self.n
        base=self._z(i);z=iv.mpc(1,0);out=[]
        for j in range(2*self.k):
            out.append(self._round(z*self._inv[j] if raw else z));z*=base
        return out
    def update(self,i,w,raw=True):
        assert isinstance(w,int) and self.V+abs(w)<=self.limit
        if not w:return
        vals=self.kernel(i,raw);self.V+=abs(w)
        self.state=[((a+w*x)%self.mod,(b+w*y)%self.mod) for (a,b),(x,y) in zip(self.state,vals)]
    def snapshot(self):return tuple(self.state),self.V
    def centered(self,state):
        f=lambda x:x if x<self.mod//2 else x-self.mod
        return [(f(x),f(y)) for x,y in state]
    def check(self,c,state,V):
        if not(0<=V<=self.limit and len(c)<=self.k and all(0<=a<self.n and isinstance(w,int) and 0<abs(w)<=self.bound for a,w in c.items())):return False
        cand=[(0,0)]*(2*self.k)
        for a,w in c.items():cand=[(x+w*u,y+w*v) for (x,y),(u,v) in zip(cand,self.kernel(a,False))]
        tol=V+sum(abs(w) for w in c.values())
        return all(max(abs(x-u),abs(y-v))<=tol for (x,y),(u,v) in zip(self.centered(state),cand))
    def decode(self,state,V):
        self._prec();ms=[mp.mpc(a,b)/self.scale for a,b in self.centered(state)]
        if self.check({},state,V):return {}
        for s in range(1,self.k+1):
            try:
                H=mp.matrix([[ms[i+j] for j in range(s)] for i in range(s)])
                a=list(mp.lu_solve(H,mp.matrix([-ms[i+s] for i in range(s)])))
                poly=[mp.mpc(1)]+list(reversed(a))
                if s==1:roots=[-poly[1]]
                elif s==2:
                    d=mp.sqrt(poly[1]**2-4*poly[2]);roots=[(-poly[1]+d)/2,(-poly[1]-d)/2]
                else:
                    # Initial estimates from ordinary precision, then multiprecision Newton.
                    import numpy as np
                    roots=[mp.mpc(complex(x)) for x in np.roots([complex(x) for x in poly])]
                    der=[poly[j]*(s-j) for j in range(s)]
                    for j,r in enumerate(roots):
                        for _ in range(30):
                            step=mp.polyval(poly,r)/mp.polyval(der,r);r-=step
                            if abs(step)<mp.ldexp(1,-self.bits+20):break
                        roots[j]=r
                xs=[int(mp.nint(mp.arg(r)*self.n/(2*mp.pi)))%self.n for r in roots]
                if len(set(xs))!=s:continue
                z=[mp.exp(2j*mp.pi*mp.mpf(x)/self.n) for x in xs]
                weights=mp.lu_solve(mp.matrix([[v**j for v in z] for j in range(s)]),mp.matrix(ms[:s]))
                c={x:int(mp.nint(w.real)) for x,w in zip(xs,weights)}
                if self.check(c,state,V):return c
            except (ZeroDivisionError,ValueError,ArithmeticError):continue
        raise ValueError('numerical candidate solver did not find a certified solution')

    def decode_stencil(self,state,V):
        """Special-case candidate: y=w T^a (1-T^A)(1-T^B) delta.
        Only public stencil shape is assumed, not location or weight.
        Always require the same general candidate certificate.
        """
        if self.k<4:raise ValueError('stencil requires budget four')
        self._prec();ms=[mp.mpc(a,b)/self.scale for a,b in self.centered(state)]
        def diff(x):
            x%=self.n
            if x>self.n//2:x-=self.n
            t=mp.pi*mp.mpf(x)/self.n;s=mp.sin(t)
            return mp.mpc(2*s*s,-2*s*mp.cos(t))
        u=ms[1]/(diff(1)*diff(self.q));v=ms[2]/(diff(2)*diff(2*self.q))
        if not u:raise ValueError('zero stencil moment')
        base=v/u;origin=int(mp.nint(mp.arg(base)*self.n/(2*mp.pi)))%self.n
        w=int(mp.nint((u/mp.exp(2j*mp.pi*mp.mpf(origin)/self.n)).real))
        c={origin:w,(origin+1)%self.n:-w,(origin+self.q)%self.n:-w,(origin+self.q+1)%self.n:w}
        if not self.check(c,state,V):raise ValueError('stencil candidate not certified')
        return c
