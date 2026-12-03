from pathlib import Path
import subprocess,json,random,time
HERE=Path(__file__).resolve().parent
N=3214875667906916125641509632201046058228737366015061217983983920246877929326519894576899925573182793842871050828019790428585302081399091596950210288136868939054086328158462417873968828550257355242766283808100139079401257180153144961045400908125384474167700862815788747696603992256423593384464606037041453619875976950740622387267774436549226661157803552111719602088095165706375543040
rng=random.Random(1320)
def history(n,a,b,m,gate=False):
    out=[]; rec=[]
    while True:
        A,ar=divmod(a,m);B,br=divmod(b,m);h=(ar*(n-1)+br)//m;bn=m-br+ar-1
        if gate:
            r=subprocess.run([str(HERE/'euclid')],input=f'floor 1279 1279 0 {n} {a} {b} {m}\n',text=True,capture_output=True,check=True,timeout=60).stdout.split()
            assert r[0]=='PASS' and list(map(int,r[5:]))==[A,B,ar,br,h,bn]
            rec.append(dict(forward_gates=int(r[1]),roundtrip_gates=int(r[2]),logical_bits=int(r[3]),seconds=float(r[4])))
            A,B,ar,br,h,bn=map(int,r[5:])
        out.append((n,A,B,h))
        if not h:return out,rec
        n,a,b,m=h,m,bn,ar

def brute(n,a,b,m):
    y=[(a*i+b)//m for i in range(n)]
    return [sum(y),sum(i*v for i,v in enumerate(y)),sum(v*v for v in y)]
def batch(w,tests,tag):
    p=(1<<w)-1;payload='\n'.join(' '.join(map(str,[len(h),*(x for row in h for x in row)])) for h,_ in tests)+'\n'
    start=time.perf_counter();r=subprocess.run([str(HERE/'contract'),str(HERE/f'add{w}.txt')],input=payload,text=True,capture_output=True,check=True,timeout=150)
    rows=r.stdout.splitlines();assert len(rows)==len(tests);records=[]
    for (hist,expected),line in zip(tests,rows):
        t=line.split();assert t[0]=='PASS';g,gg,mem,nodes,muls=map(int,t[1:6]);out=list(map(int,t[7:]));want=[6*x%p for x in expected];assert out==want,(hist,out,want);assert g==(1896*w*w+2742*w-2000)*len(hist)+3*w;assert gg==2*g and nodes==38*len(hist) and muls==12*len(hist);assert mem==(42*len(hist)+10)*w-2
        records.append(dict(depth=len(hist),forward_gates=g,roundtrip_gates=gg,logical_bits=mem,seconds=float(t[6]),result=[str(x) for x in out]))
    print(tag,len(records),'passed',round(time.perf_counter()-start,3),flush=True);return records

def main():
    start=time.perf_counter();groups={};integers=[]
    for w in (3,5,7,17,31):
        p=(1<<w)-1;tests=[]
        if w==3:jobs=[(n,a,b,m) for n in range(1,7) for a in range(7) for b in range(7) for m in range(1,7)]
        else:jobs=[(rng.randrange(1,min(p,100)),rng.randrange(min(p,1000)),rng.randrange(min(p,1000)),rng.randrange(1,min(p,1000))) for _ in range(50)]
        for x in jobs:
            h,_=history(*x)
            if all(0<=v<p for row in h for v in row):tests.append((h,brute(*x)))
        groups[f'direct_w{w}']=batch(w,tests,f'direct_w{w}')
    w=1279;n=N//5;m=N//2;a=m-1;b=0
    s1=n*(n-1)//2;s2=n*(n-1)*(2*n-1)//6
    expected=[s1-(n-1),s2-s1,s2-2*s1+(n-1)]
    h,integers=history(n,a,b,m,True);assert len(h)==2
    groups['full_width_two_layer']=batch(w,[(h,expected)],'full_width_two_layer')
    n=N//7;A=N//11;B=N//13;m=3;a=A*m;b=B*m
    s1=n*(n-1)//2;s2=n*(n-1)*(2*n-1)//6
    exp=[A*s1+B*n,A*s2+B*s1,A*A*s2+2*A*B*s1+B*B*n]
    h2,ints=history(n,a,b,m,True);integers+=ints;groups['full_width_affine']=batch(w,[(h2,exp)],'full_width_affine')
    r=dict(status='PASS',counts={k:len(v) for k,v in groups.items()},integer_history_layers=integers,contraction_checks=sum(map(len,groups.values())),contraction_roundtrip_gates=sum(x['roundtrip_gates'] for v in groups.values() for x in v),integer_roundtrip_gates=sum(x['roundtrip_gates'] for x in integers),full_width={k:v for k,v in groups.items() if k.startswith('full')},seconds=time.perf_counter()-start,scope='CPU Fredkin simulation; degree-two scaled mixed moments on supplied normalized histories; integer history produced by Phase 13T gates in separate host-mediated invocations; not a unified continuous integer+moment circuit')
    (HERE/'receipt.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items() if k!='full_width'},indent=2),flush=True)
if __name__=='__main__':main()
