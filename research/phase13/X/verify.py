from pathlib import Path
import json,subprocess,random,sys,time,math
H=Path(__file__).resolve().parent
N=3214875667906916125641509632201046058228737366015061217983983920246877929326519894576899925573182793842871050828019790428585302081399091596950210288136868939054086328158462417873968828550257355242766283808100139079401257180153144961045400908125384474167700862815788747696603992256423593384464606037041453619875976950740622387267774436549226661157803552111719602088095165706375543040
rng=random.Random(13024)
def depth(n,a,b,m):
 d=0
 while True:
  a%=m;b%=m;h=(a*(n-1)+b)//m;d+=1
  if not h:return d
  n,a,b,m=h,m,m-b+a-1,a
def need(x):
 n,a,b,m,c=x;b%=m
 return max(depth(n,a,b,m),depth(n,a,b+m-c,m))
def brute(x,J):
 n,a,b,m,c=x
 return [sum(i**j for i in range(n) if (a*i+b)%m<c) for j in range(J+1)]
def power(n,J):
 out=[n]
 for j in range(1,J+1):
  q,r=divmod(n**(j+1)-sum(math.comb(j+1,t)*out[t] for t in range(j)),j+1);assert r==0;out.append(q)
 return out
def batch(w,J,jobs,label):
 p=(1<<w)-1;t=time.perf_counter();payload='\n'.join(' '.join(map(str,[d,*x])) for x,d,y in jobs)+'\n'
 proc=subprocess.run([str(H/'restricted'),str(H/f'add{w}.txt'),str(J)],input=payload,text=True,capture_output=True,check=True,timeout=240)
 lines=proc.stdout.splitlines();assert len(lines)==len(jobs);records=[];fixed={}
 for (x,d,y),line in zip(jobs,lines):
  s=line.split();assert s[0]=='PASS';g,gg,mem,ig,cg,tg,og=map(int,s[1:8]);done,ops=map(int,s[9:11]);out=list(map(int,s[11:]));wantdone=int(d>=need(x));want=[v%p for v in y] if wantdone else [0]*(J+1)
  assert (done,out)==(wantdone,want),(w,J,x,d,done,out,wantdone,want)
  assert gg==2*g and g==ig+cg+tg+og
  assert ig==4*d*(490*w*w+588*w+71);assert tg==4*(d-1)*(26*w-2);assert og==112*w*w+158*w
  v=[g,mem,ig,cg,tg,og,ops];assert fixed.setdefault(d,v)==v
  records.append(dict(depth=d,done=done,forward_gates=g,roundtrip_gates=gg,logical_bits=mem,integer_gates=ig,contraction_gates=cg,transfer_gates=tg,offset_gates=og,dag_ops=ops,seconds=float(s[8]),result=list(map(str,out))))
 r=dict(label=label,width=w,max_power=J,cases=len(records),complete=sum(v['done'] for v in records),incomplete=sum(1-v['done'] for v in records),verified_residues=sum(J+1 for v in records if v['done']),roundtrip_gates=sum(v['roundtrip_gates'] for v in records),seconds=time.perf_counter()-t,fixed_resources=fixed)
 if w==1279:r['records']=records;r['inputs']=[dict(parameters=list(map(str,x)),depth=d,expected=list(map(str,y))) for x,d,y in jobs]
 (H/f'receipt_{label}.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items() if k not in ('fixed_resources','records','inputs')}),flush=True);return r
def main():
 mode=sys.argv[1] if len(sys.argv)>1 else 'small'
 if mode=='small':
  for w,J,count in [(3,2,0),(5,3,80),(7,4,50),(17,5,15),(31,7,4)]:
   p=(1<<w)-1
   xs=[(n,a,b,m,c) for n in range(1,7) for a in range(7) for b in range(7) for m in range(1,4) for c in range(m+1)] if count==0 else [(rng.randrange(1,min(p,80)),rng.randrange(min(p,400)),rng.randrange(min(p,400)),m,rng.randrange(m+1)) for m in (rng.randrange(1,min(p//2+1,400)) for _ in range(count))]
   jobs=[]
   for i,x in enumerate(xs):
    d=need(x);y=brute(x,J);jobs.append((x,d,y))
    if i%19==0:jobs.append((x,d+1,y))
    if i%13==0 and d>1:jobs.append((x,d-1,y))
   batch(w,J,jobs,f'w{w}_j{J}')
 elif mode=='full1':
  n=N//7;m=N//2;c=n//3;x=(n,1,m+7,m,c)
  batch(1279,1,[(x,need(x),power(c-7,1))],mode)
 elif mode=='full0':
  n=N//5;m=N//2;c=m-n//3;x=(n,m-1,0,m,c)
  batch(1279,0,[(x,need(x),[n-n//3])],mode)
 elif mode=='fullboundary':
  n=N//7;m=N//2;x=(n,0,2*m-1,m,m)
  batch(1279,1,[(x,1,power(n,1))],mode)
 else:raise ValueError(mode)
if __name__=='__main__':main()
