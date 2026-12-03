from pathlib import Path
import subprocess,random,time,json,sys,math
HERE=Path(__file__).resolve().parent
N=3214875667906916125641509632201046058228737366015061217983983920246877929326519894576899925573182793842871050828019790428585302081399091596950210288136868939054086328158462417873968828550257355242766283808100139079401257180153144961045400908125384474167700862815788747696603992256423593384464606037041453619875976950740622387267774436549226661157803552111719602088095165706375543040
rng=random.Random(1321)
def pairs(D):return [(r,t-r) for t in range(D+1) for r in range(t+1)]
def history(n,a,b,m):
    d=0
    while True:
        A,ar=divmod(a,m);B,br=divmod(b,m);h=(ar*(n-1)+br)//m;d+=1
        if not h:return d
        n,a,b,m=h,m,m-br+ar-1,ar

def brute(x,D):
    n,a,b,m=x;y=[(a*i+b)//m for i in range(n)]
    return [sum(i**r*v**s for i,v in enumerate(y)) for r,s in pairs(D)]
def sums(n,D):
    out=[n]
    for r in range(1,D+1):
        num=n**(r+1)-sum(math.comb(r+1,j)*out[j] for j in range(r));q,rem=divmod(num,r+1);assert not rem;out.append(q)
    return out

def shifted(n,D):
    ps=sums(n,D)
    return [sum(math.comb(s,j)*(-1)**(s-j)*(ps[r+j]-(r+j==0)) for j in range(s+1))+(r==0 and s==0) for r,s in pairs(D)]
def affine(n,A,B,D):
    ps=sums(n,D);return [sum(math.comb(s,j)*A**j*B**(s-j)*ps[r+j] for j in range(s+1)) for r,s in pairs(D)]
def batch(w,D,jobs,label):
    p=(1<<w)-1;start=time.perf_counter();payload='\n'.join(' '.join(map(str,[d,*x])) for x,d,y in jobs)+'\n'
    r=subprocess.run([str(HERE/'generalized'),str(HERE/f'add{w}.txt'),str(D)],input=payload,text=True,capture_output=True,check=True,timeout=300)
    lines=r.stdout.splitlines();assert len(lines)==len(jobs);records=[];fixed={}
    for (x,d,y),line in zip(jobs,lines):
        s=line.split();assert s[0]=='PASS';g,gg,mem,ig,cg,tg=map(int,s[1:7]);done,ops=map(int,s[8:10]);out=list(map(int,s[10:]));wantdone=int(d>=history(*x));want=[v%p for v in y] if wantdone else [0]*len(pairs(D));assert (done,out)==(wantdone,want),(w,D,x,d,done,out,wantdone,want)
        assert g==ig+cg+tg and gg==2*g;assert ig==2*d*(490*w*w+588*w+71);assert tg==2*(d-1)*(26*w-2)
        v=(g,mem,ig,cg,tg,ops);assert fixed.setdefault(d,v)==v
        records.append(dict(depth=d,done=done,forward_gates=g,roundtrip_gates=gg,logical_bits=mem,integer_gates=ig,contraction_gates=cg,transfer_gates=tg,dag_ops=ops,seconds=float(s[7]),result=[str(v) for v in out]))
    receipt=dict(label=label,width=w,degree=D,cases=len(records),complete=sum(v['done'] for v in records),incomplete=sum(1-v['done'] for v in records),verified_residues=sum(len(v['result']) for v in records if v['done']),roundtrip_gates=sum(v['roundtrip_gates'] for v in records),seconds=time.perf_counter()-start,fixed_resources={str(k):v for k,v in fixed.items()})
    if w==1279:receipt['records']=records;receipt['inputs']=[dict(n=str(x[0]),a=str(x[1]),b=str(x[2]),m=str(x[3]),depth=d) for x,d,y in jobs]
    print(json.dumps({k:v for k,v in receipt.items() if k not in ('records','inputs','fixed_resources')}),flush=True)
    (HERE/f'receipt_{label}.json').write_text(json.dumps(receipt,indent=2)+'\n');return receipt

def main():
    mode=sys.argv[1] if len(sys.argv)>1 else 'small'
    if mode=='small':
        for w,D,count in [(3,3,0),(5,4,120),(7,5,70),(17,6,25),(31,8,10)]:
            p=(1<<w)-1;xs=[(n,a,b,m) for n in range(1,7) for a in range(7) for b in range(7) for m in range(1,4)] if not count else [(rng.randrange(1,min(p,90)),rng.randrange(min(p,700)),rng.randrange(min(p,700)),rng.randrange(1,min(p//2+1,700))) for _ in range(count)]
            jobs=[]
            for idx,x in enumerate(xs):
                d=history(*x);y=brute(x,D);jobs.append((x,d,y))
                if idx%7==0:jobs.append((x,d+1,y))
                if idx%5==0 and d>1:jobs.append((x,d-1,y))
            batch(w,D,jobs,f'w{w}_d{D}')
    elif mode=='full3':
        n=N//5;m=N//2;x=(n,m-1,0,m);assert n<m and history(*x)==2
        batch(1279,3,[(x,2,shifted(n,3))],mode)
    elif mode=='full4':
        n=N//7;A=N//11;B=N//13;x=(n,A*3,B*3,3);assert history(*x)==1
        batch(1279,4,[(x,1,affine(n,A,B,4))],mode)
    else:raise ValueError(mode)
if __name__=='__main__':main()
