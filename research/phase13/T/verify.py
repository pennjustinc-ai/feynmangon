"""Independent integer reference checks; no host-derived quotient/remainder given to runner."""
from pathlib import Path
import subprocess,json,time,random,math,collections
HERE=Path(__file__).resolve().parent
N=3214875667906916125641509632201046058228737366015061217983983920246877929326519894576899925573182793842871050828019790428585302081399091596950210288136868939054086328158462417873968828550257355242766283808100139079401257180153144961045400908125384474167700862815788747696603992256423593384464606037041453619875976950740622387267774436549226661157803552111719602088095165706375543040
Q=1<<1236
rng=random.Random(1319)
counts=collections.Counter(); gates=collections.Counter(); full=[]
def gd(w,v):return (56*w+53)*v+3*w

def ref(job):
    mode,w,v,d,*args=job
    if mode=='div':
        a,b,qi,ri=args;q,r=divmod(a,b) if b else ((1<<v)-1,a)
        return [q^qi,r^ri],gd(w,v),3*v+5*w+4
    if mode=='euclid':
        a,b=args
        for _ in range(d):a,b=b,a%b if b else 0
        # when b==0 input a remains the last nonzero gcd, even if padded away.
        result=math.gcd(*args) if not b else 0
        step=gd(w,w)+17*w-4
        return [result,int(b==0)],2*d*step+(d+1)*(19*w-6)+16*w-5,(d+8)*w+6
    n,a,b,m=args;A,ar=divmod(a,m);B,br=divmod(b,m);h=(ar*(n-1)+br)//m
    return [A,B,ar,br,h,m-br+ar-1],490*w*w+588*w+71,34*w+15

def batch(jobs,tag,record=False):
    if not jobs:return []
    payload='\n'.join(' '.join(map(str,j)) for j in jobs)+'\n'
    p=subprocess.run([str(HERE/'euclid')],input=payload,text=True,capture_output=True,check=True,timeout=120)
    rows=p.stdout.splitlines();assert len(rows)==len(jobs),p.stderr
    out=[]
    for job,line in zip(jobs,rows):
        tok=line.split();assert tok[0]=='PASS';f,g,mem=map(int,tok[1:4]);dt=float(tok[4]);actual=list(map(int,tok[5:]));want,wantg,wantmem=ref(job)
        assert actual==want,(job,actual,want);assert f==wantg and g==2*f and mem==wantmem,(job,f,wantg,mem,wantmem)
        counts[tag]+=1;gates[tag]+=g
        rec=dict(tag=tag,input=[str(x) for x in job],result=[str(x) for x in actual],forward_gates=f,forward_inverse_gates=g,logical_bits=mem,rails=2*mem+2,forward_inverse_seconds=dt)
        if record:full.append(rec)
        out.append(actual)
    return out

def main():
    start=time.perf_counter()
    batch([('div',w,w,0,a,b,0,0) for w in range(1,6) for a in range(1<<w) for b in range(1<<w)],'exhaustive_division')
    jobs=[]
    for w in (1,2,3,4,8,16,32,64):
        for i in range(30):
            v=w if i%2 else 2*w;a=rng.randrange(1<<v);b=rng.randrange(int(v>w),1<<w);jobs.append(('div',w,v,0,a,b,rng.randrange(1<<v),rng.randrange(1<<w)))
    batch(jobs,'random_xor_and_wide_division')
    batch([('euclid',w,w,2*w,a,b) for w in range(1,5) for a in range(1<<w) for b in range(1<<w)],'exhaustive_padded_euclid')
    batch([('euclid',w,w,rng.randrange(1,12),rng.randrange(1<<w),rng.randrange(1<<w)) for w in (4,8,16,32,64) for _ in range(20)],'random_budgeted_euclid')
    batch([('floor',w,w,0,n,a,b,m) for w in range(1,4) for n in range(1,1<<w) for a in range(1<<w) for b in range(1<<w) for m in range(1,1<<w)],'exhaustive_floor_layers')
    batch([('floor',w,w,0,rng.randrange(1,1<<w),rng.randrange(1<<w),rng.randrange(1<<w),rng.randrange(1,1<<w)) for w in (4,8,16,32,64) for _ in range(20)],'random_floor_layers')
    w=1279;U=1<<w
    batch([('div',w,w,0,N-1,Q,0,0),('div',w,w,0,U-1,U-2,U-1,U-1),('div',w,w,0,N,0,0,0),('div',w,w,0,0,N,0,0),('div',w,w,0,N,N,0,0),('div',w,2*w,0,(N-1)*(N-2)+7,N-3,0,0)],'full_width_division',True)
    # Width remains full even for small divisors. Short schedules may be insufficient.
    batch([('euclid',w,w,4,N,Q),('euclid',w,w,4,N,1280),('euclid',w,w,6,13*(N//1280),8*(N//1280)),('euclid',w,w,2,N,0)],'full_width_euclid',True)
    # Derive actual public Phase 13O k=4 parameters, without importing an observer.
    m=N//(2*Q);A=m*Q;B=1-(m+1)*Q;g=math.gcd(N,B);K=N//g;h=math.gcd(N,A)//g;L=K//h;bi=pow(B//g,-1,K);ai=pow((A//g*bi%K)//h,-1,L);R=9;blocks=L//R-1
    # Actual precompute job v=0 and a query-dependent restricted floor job at address 123.
    j=(123//g*bi)%K;t=j//h;J=t*ai%L
    for name,params in [('public_precompute',(blocks,R*ai,0,L)),('raw_address_123',(blocks,R*ai,L-J,L))]:
        # Three layers; host passes previous circuit outputs to next invocation, NOT a continuous gate history.
        for layer in range(3):
            n,a,b,m=params
            if not n or not m:break
            result=batch([('floor',w,w,0,n,a,b,m)],name+'_floor_layer',True)[0]
            _,_,ar,br,height,bnext=result
            if not height:break
            params=(height,m,bnext,ar)
    batch([('floor',w,w,0,U-1,U-1,U-1,U-1),('floor',w,w,0,U-1,U-2,U-2,U-1),('floor',w,w,0,1,N-1,N-2,N)],'full_width_floor_boundary',True)
    for line in ['div 4 8 0 5 0 0 0','floor 4 4 0 0 1 2 3','floor 4 4 0 1 2 3 0']:
        r=subprocess.run([str(HERE/'euclid')],input=line+'\n',text=True,capture_output=True);assert r.returncode!=0;counts['invalid_input_rejection']+=1
    receipt=dict(status='PASS',width=1279,counts=dict(counts),total_verification_units=sum(counts.values()),executed_fredkin_operations=sum(gates.values()),gates_by_category=dict(gates),full_width_runs=full,elapsed_seconds=time.perf_counter()-start,scope='CPU dual-rail Fredkin simulation; exact quotient/remainder, padded gcd, single nonnegative floor transposition. Host chains floor layers; no mixed-moment contraction, no complete reversible raw observer, no GPU or physical advantage.')
    (HERE/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps({k:v for k,v in receipt.items() if k!='full_width_runs'},indent=2))
if __name__=='__main__':main()
