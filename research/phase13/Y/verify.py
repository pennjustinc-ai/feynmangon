import json,random,subprocess,time,sys
from pathlib import Path
from observe import N,P,Q
from deterministic import Deterministic,floor_weighted,powersums
H=Path(__file__).resolve().parent
rng=random.Random(13025)
def depth(n,a,b,m):
 d=0
 while True:
  a%=m;b%=m;h=(a*(n-1)+b)//m;d+=1
  if not h:return d
  n,a,b,m=h,m,m-b+a-1,a

def run(w,J,params,K,jobs,label):
 n,a,b,m=params;p=(1<<w)-1;b%=m;params=(n,a,b,m)
 payload=' '.join(map(str,(*params,*K)))+'\n'+'\n'.join(f'{d} {c}' for c,d,y in jobs)+'\n'
 t=time.perf_counter();proc=subprocess.run([str(H/'specialized'),str(H/f'add{w}.txt'),str(J)],input=payload,text=True,capture_output=True,check=True,timeout=240)
 lines=proc.stdout.splitlines();assert len(lines)==len(jobs);records=[];fixed={}
 for (c,d,y),line in zip(jobs,lines):
  s=line.split();assert s[0]=='PASS';g,gg,mem,ig,cg,tg,og=map(int,s[1:8]);done,ops=map(int,s[9:11]);out=list(map(int,s[11:]));wantdone=int(d>=depth(n,a,b+m-c,m));want=[v%p for v in y] if wantdone else [0]*(J+1)
  assert (done,out)==(wantdone,want),(params,c,d,out,want)
  assert gg==2*g and g==ig+cg+tg+og
  assert ig==2*d*(490*w*w+588*w+71) and tg==2*(d-1)*(26*w-2) and og==42*w,(ig,tg,og,w,d)
  v=[g,mem,ig,cg,tg,og,ops];assert fixed.setdefault(d,v)==v
  records.append(dict(cutoff=str(c),depth=d,done=done,forward_gates=g,roundtrip_gates=gg,logical_bits=mem,integer_gates=ig,contraction_gates=cg,transfer_gates=tg,offset_gates=og,dag_ops=ops,seconds=float(s[8]),result=list(map(str,out))))
 return dict(label=label,width=w,max_power=J,cases=len(records),complete=sum(v['done'] for v in records),incomplete=sum(1-v['done'] for v in records),verified_residues=sum(J+1 for v in records if v['done']),roundtrip_gates=sum(v['roundtrip_gates'] for v in records),seconds=time.perf_counter()-t,public_parameters=list(map(str,params)),public_baseline=list(map(str,K)),records=records if w==1279 else [],fixed_resources=fixed)
def save(label,obj):
 (H/f'receipt_{label}.json').write_text(json.dumps(obj,indent=2)+'\n');print(label,json.dumps({k:v for k,v in obj.items() if k not in ('records','fixed_resources','public_parameters','public_baseline','configs','geometry','queries')}),flush=True)
def small():
 results=[]
 for w,J,configs in [(3,2,[(n,a,b,m) for n in (1,3,6) for a in (0,1,6) for m in (1,2,3) for b in (-1,0,5)]),(5,3,[]),(7,4,[]),(17,5,[]),(31,7,[])]:
  p=(1<<w)-1
  if not configs:
   for i in range(8):
    m=rng.randrange(1,min(p//2+1,60));configs.append((rng.randrange(1,min(p,60)),rng.randrange(min(p,120)),rng.randrange(-100,100),m))
  for n,a,b,m in configs:
   b%=m;K=[sum(i**j*(1+(a*i+b)//m) for i in range(n))%p for j in range(J+1)];jobs=[]
   for c in (range(m+1) if w==3 else sorted({0,m,m//2,rng.randrange(m+1)})):
    d=depth(n,a,b+m-c,m);y=[sum(i**j for i in range(n) if (a*i+b)%m<c) for j in range(J+1)];jobs.append((c,d,y))
    if c==0:jobs.append((c,d+1,y))
    if c==m and d>1:jobs.append((c,d-1,y))
   results.append(run(w,J,(n,a,b,m),K,jobs,'small'))
 save('small',dict(cases=sum(x['cases'] for x in results),complete=sum(x['complete'] for x in results),incomplete=sum(x['incomplete'] for x in results),verified_residues=sum(x['verified_residues'] for x in results),roundtrip_gates=sum(x['roundtrip_gates'] for x in results),seconds=sum(x['seconds'] for x in results),configs=results))
def full():
 n=N//7;m=N//2;b=7;c=n//3;J=1;K=[n%P,(n*(n-1)//2)%P];q=c-7
 y=[q,q*(q-1)//2];d=depth(n,1,b+m-c,m)
 save('full',run(1279,J,(n,1,b,m),K,[(c,d,y)],'full'))
def fast(jobs,d):
 payload=f'{P} {d}\n'+'\n'.join(' '.join(map(str,x)) for x in jobs)+'\n';t=time.perf_counter();out=list(map(int,subprocess.check_output([str(H/'floor_fast')],input=payload,text=True,timeout=180).split()));assert len(out)==len(jobs)*d
 return [out[i:i+d] for i in range(0,len(out),d)],time.perf_counter()-t
def taper(n,a,m,lanes,w=1279):
 # Bound each input word for a public Euclidean chain. n <= m at every active layer.
 assert n<=m
 widths=[];bmax=2*m-1
 while True:
  widths.append(max(2,a.bit_length(),m.bit_length(),n.bit_length(),bmax.bit_length()))
  ar=a%m
  if not ar:break
  n=ar;bmax=m+ar-1;a,m=m,ar
 G=lambda x:490*x*x+588*x+71
 full=2*len(widths)*G(w);tapered=2*sum(map(G,widths))
 return dict(widths=widths,width_bound='max(bit_length(n_bound),bit_length(a),bit_length(m),bit_length(b_bound))',fixed_width_integer_gates_per_lane=full,tapered_integer_gates_per_lane=tapered,fixed_width_integer_gates_9_lanes=lanes*full,tapered_integer_gates_9_lanes=lanes*tapered,taper_ratio=full/tapered,scope='Analytical projection of local integer Floor cores only; excludes transfer, variable-width embedding, flag and polynomial contraction. Not executed.')
def geometry():
 x=Deterministic(k=4);d=x.d;n=x.blocks;a=x.R*x.ai;m=x.L
 bs=[v*x.ai%m for v in range(x.R)];J=x.coords(123)[1]*x.ai%m
 low,t1=fast([(1,n,a,b,m,0) for b in bs],d);ss=powersums(n,d-1,P);K=[[(s+l)%P for s,l in zip(ss,lo)] for lo in low]
 hi,t2=fast([(1,n,a,b+m-J,m,0) for b in bs],d)
 ref,t3=fast([(0,n,a,b,m,J) for b in bs],d)
 new=[[(x-y)%P for x,y in zip(k,h)] for k,h in zip(K,hi)];assert new==ref
 py=floor_weighted(n,a,bs[0]+m-J,m,d,P);assert py==hi[0]
 depths=[depth(n,a,b+m-J,m) for b in bs];base_depths=[depth(n,a,b,m) for b in bs]
 w=1279;bound=0;aa=a;mm=m
 while True:
  bound+=1;aa%=mm
  if aa==0:break
  aa,mm=mm,aa
 gi=[2*z*(490*w*w+588*w+71) for z in depths]
 save('geometry',dict(k=4,lanes=len(bs),moments=d,verified_residues=len(bs)*d,public_setup_seconds=t1,shifted_seconds=t2,reference_seconds=t3,depths=depths,base_depths=base_depths,public_depth_bound=bound,projected_integer_gates_per_lane=gi,projected_integer_gates_all_lanes=sum(gi),geometry=dict(n=str(n),a=str(a),m=str(m),cut=str(J)),queries=[dict(b=str(b),baseline=list(map(str,k)),expected=list(map(str,r))) for b,k,r in zip(bs,K,ref)],independent_python_lane=0,public_fixed_budget_projection=taper(n,a,m,len(bs))))
if __name__=='__main__':globals()[sys.argv[1]]()
