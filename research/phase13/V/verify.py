from pathlib import Path
import subprocess,json,random,time
HERE=Path(__file__).resolve().parent
N=3214875667906916125641509632201046058228737366015061217983983920246877929326519894576899925573182793842871050828019790428585302081399091596950210288136868939054086328158462417873968828550257355242766283808100139079401257180153144961045400908125384474167700862815788747696603992256423593384464606037041453619875976950740622387267774436549226661157803552111719602088095165706375543040
rng=random.Random(1320)
def history(n,a,b,m):
    out=[]
    while True:
        A,ar=divmod(a,m); B,br=divmod(b,m);h=(ar*(n-1)+br)//m;bn=m-br+ar-1
        out.append((n,A,B,h))
        if not h:return out
        n,a,b,m=h,m,bn,ar

def brute(n,a,b,m):
    y=[(a*i+b)//m for i in range(n)]
    return [sum(y),sum(i*v for i,v in enumerate(y)),sum(v*v for v in y)]
def batch(w,jobs,tag):
    p=(1<<w)-1;payload='\n'.join(' '.join(map(str,[d,*x])) for x,d,expect in jobs)+'\n';start=time.perf_counter()
    r=subprocess.run([str(HERE/'continuous'),str(HERE/f'add{w}.txt')],input=payload,text=True,capture_output=True,check=True,timeout=120)
    lines=r.stdout.splitlines();assert len(lines)==len(jobs);records=[]
    for (x,d,expect),line in zip(jobs,lines):
        s=line.split();assert s[0]=='PASS';g,gg,mem,ig,cg,tg=map(int,s[1:7]);done=int(s[8]);out=list(map(int,s[9:]));wantdone=int(d>=len(history(*x)));want=[6*v%p for v in expect] if wantdone else [0]*3
        assert (done,out)==(wantdone,want),(x,d,done,out,wantdone,want)
        assert ig==2*d*(490*w*w+588*w+71);assert cg==d*(1896*w*w+2742*w-2000)+25*w-5;assert tg==2*(d-1)*(26*w-2)
        assert g==ig+cg+tg and gg==2*g and mem==(48*d+35)*w+d+14,(mem,(48*d+35)*w+d+14)
        records.append(dict(depth=d,done=done,forward_gates=g,roundtrip_gates=gg,logical_bits=mem,integer_gates=ig,contraction_gates=cg,transfer_gates=tg,seconds=float(s[7]),result=[str(v) for v in out]))
    print(tag,len(records),'passed',round(time.perf_counter()-start,3),flush=True);return records

def main():
    import sys
    start=time.perf_counter();groups={};mode=sys.argv[1] if len(sys.argv)>1 else 'all'
    if mode in ('all','small'):
        for w in (3,5,7,17,31):
            p=(1<<w)-1;jobs=[]
            xs=[(n,a,b,m) for n in range(1,7) for a in range(7) for b in range(7) for m in range(1,4)] if w==3 else [(rng.randrange(1,min(p,100)),rng.randrange(min(p,1000)),rng.randrange(min(p,1000)),rng.randrange(1,min(p//2+1,1000))) for _ in range(40)]
            for x in xs:
                d=len(history(*x));y=brute(*x);jobs.extend([(x,d,y),(x,d+1,y)])
                if d>1:jobs.append((x,d-1,y))
            groups[f'width_{w}']=batch(w,jobs,f'width_{w}')
    if mode in ('all','full','two','short','padded'):
        n=N//5;m=N//2;a=m-1;b=0;s1=n*(n-1)//2;s2=n*(n-1)*(2*n-1)//6
        exp=[s1-(n-1),s2-s1,s2-2*s1+(n-1)]
        if mode in ('all','full','two'): groups['full_two_layer']=batch(1279,[((n,a,b,m),2,exp)],'full_two_layer')
        if mode in ('all','full','short'): groups['full_insufficient']=batch(1279,[((n,a,b,m),1,exp)],'full_insufficient')
        n=N//7;A=N//11;B=N//13;m=3;a=A*m;b=B*m;s1=n*(n-1)//2;s2=n*(n-1)*(2*n-1)//6
        exp=[A*s1+B*n,A*s2+B*s1,A*A*s2+2*A*B*s1+B*B*n]
        if mode in ('all','full','padded'): groups['full_affine_padded']=batch(1279,[((n,a,b,m),2,exp)],'full_affine_padded')
    r=dict(status='PASS',counts={k:len(v) for k,v in groups.items()},complete=sum(x['done'] for v in groups.values() for x in v),incomplete=sum(1-x['done'] for v in groups.values() for x in v),roundtrip_gates=sum(x['roundtrip_gates'] for v in groups.values() for x in v),full_width={k:v for k,v in groups.items() if k.startswith('full')},seconds=time.perf_counter()-start,scope='Continuous CPU Fredkin simulation: original four inputs only, fixed public depth, gate-generated history, scaled degree-two moments and clean full inverse. Domain n>0, all inputs canonical, m<=p/2.')
    (HERE/f'receipt_{mode}.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items() if k!='full_width'},indent=2),flush=True)
if __name__=='__main__':main()
