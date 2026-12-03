import json,random,subprocess,time
from pathlib import Path
H=Path(__file__).resolve().parent
R=random.Random(13026)
def bits(x):return max(1,x.bit_length())
def divcost(V,Q,D,R):return 2*V+Q+R+sum(44*(V-i)+6+4*(D%(1<<(V-i))).bit_count() for i in range(Q) if bits(D)<=V-i)
def schedule(n,a,b,m,budget):
 bmax=b+m;out=[]
 for i in range(budget):
  ar=a%m;nw=bits(n);mw=bits(m);bw=max(bits(bmax),mw);hw=bits(ar);qb=bits(bmax//m);pw=max(bits(ar*(n-1)+m-1),mw,nw);tw=bits(m+ar-1)
  g=2*divcost(bw,qb,m,mw)+2*divcost(pw,hw,m,0)+54*nw-4+4*min(nw,pw)+20*sum(pw-j for j in range(bits(ar)) if (ar>>j)&1)+4*mw+20*pw+qb+mw+hw+25*tw+4*min(mw,tw)+16*hw-4
  out.append(dict(a=str(a),m=str(m),A=str(a//m),ar=str(ar),nw=nw,bw=bw,mw=mw,hw=hw,qb=qb,pw=pw,tw=tw,gates=g))
  if not ar:break
  n,a,bmax,m=ar,m,m+ar-1,ar
 return out
def expected(n,a,b,m,c,sch):
 b+=m-c;out=[]
 for s in sch:
  ar=a%m;B,br=divmod(b,m);h=(ar*max(n-1,0)+br)//m;nb=m+ar-1-br if h else 0
  out.append([n,b,B,h,br,nb]);n,a,b,m=h,m,nb,ar
 return out
def run(jobs,label):
 t=time.perf_counter();p=subprocess.run([str(H/'compiled')],input=''.join(' '.join(map(str,j))+'\n' for j in jobs),text=True,stdout=subprocess.PIPE,check=True,timeout=420);it=iter(p.stdout.splitlines());records=[]
 for n,a,b,m,c,d in jobs:
  s=schedule(n,a,b,m,d);w=expected(n,a,b,m,c,s);line=next(it).split();assert line[0]=='PASS';L,g,gg,mem=map(int,line[1:5]);assert L==len(s) and gg==2*g
  for i,(x,y) in enumerate(zip(s,w)):
   row=list(map(int,next(it).split()));assert row[:-1]==y,(label,n,a,b,m,c,d,i,row,y);assert row[-1]==x['gates'],(row[-1],x['gates'],x)
  off=2*bits(m)+11*s[0]['bw'];transfer=sum(x['hw']+x['tw'] for x in s[:-1]);assert g==sum(x['gates'] for x in s)+off+transfer,(g,off,transfer)
  records.append(dict(layers=L,forward_gates=g,roundtrip_gates=gg,logical_bits=mem,seconds=float(line[5]),complete=w[-1][3]==0,inputs=list(map(str,(n,a,b,m,c,d)))))
 assert next(it,None) is None
 result=dict(label=label,cases=len(records),layers=sum(x['layers'] for x in records),completed=sum(x['complete'] for x in records),roundtrip_gates=sum(x['roundtrip_gates'] for x in records),seconds=time.perf_counter()-t,records=records if label!='small' else [])
 (H/f'receipt_{label}.json').write_text(json.dumps(result,indent=2)+'\n');print(label,{k:v for k,v in result.items() if k!='records'},flush=True);return result
if __name__=='__main__':
 import sys
 mode=sys.argv[1]
 if mode=='small':
  jobs=[(n,a,b,m,c,12) for m in range(1,8) for n in range(1,m+1) for a in range(0,2*m+1) for b in range(m) for c in range(m+1)]
  # randomized selection from exhaustive grid plus complete boundary coverage
  jobs=R.sample(jobs,2500)+[(n,a,b,m,c,1) for m in range(1,8) for n in (1,m) for a in (0,1,2*m) for b in (0,m-1) for c in (0,m)]
  for w in (17,31,63,127):
   for i in range(20):
    m=R.randrange(1,1<<w);jobs.append((R.randrange(1,m+1),R.randrange(0,2*m+1),R.randrange(m),m,R.randrange(m+1),R.randrange(1,12)))
  run(jobs,'small')
 elif mode=='full':
  g=json.loads((H/'geometry13Y.json').read_text());n,a,m,c=(int(g['geometry'][x]) for x in ('n','a','m','cut'));b=int(g['queries'][0]['b']);run([(n,a,b,m,c,3),(n,a,b,m,0,1),(n,a,b,m,m,1)],'full')
 elif mode=='actual':
  g=json.loads((H/'geometry13Y.json').read_text());n,a,m,c=(int(g['geometry'][x]) for x in ('n','a','m','cut'));b=int(g['queries'][0]['b']);run([(n,a,b,m,c,761)],'actual')
 elif mode=='geometry':
  g=json.loads((H/'geometry13Y.json').read_text());n,a,m,c=(int(g['geometry'][x]) for x in ('n','a','m','cut'));lanes=[]
  for q in g['queries']:
   b=int(q['b']);s=schedule(n,a,b,m,761);w=expected(n,a,b,m,c,s);assert len(s)==761 and w[-1][3]==0
   old=2*761*(490*1279**2+588*1279+71);taper=2*sum(490*x*x+588*x+71 for x in g['public_fixed_budget_projection']['widths']);new=sum(x['gates'] for x in s)+2*bits(m)+11*s[0]['bw']+sum(x['hw']+x['tw'] for x in s[:-1]);lanes.append(dict(b=str(b),compiled_history_forward_gates=new,old_integer_cores=old,tapered_integer_cores=taper,layers=s))
  out=dict(lanes=lanes,compiled_total=sum(x['compiled_history_forward_gates'] for x in lanes),old_total=sum(x['old_integer_cores'] for x in lanes),taper_total=sum(x['tapered_integer_cores'] for x in lanes),compiled_total_with_cleanup=2*sum(x['compiled_history_forward_gates'] for x in lanes),scope='compiled integer history only, no polynomial contraction; compiled_total is forward history construction, double for cleanup; old and taper totals already include cleanup')
  (H/'receipt_geometry.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='lanes'})
