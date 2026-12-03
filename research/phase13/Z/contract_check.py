"""Conventional modular contraction of the public schedule + reference integer history.
The gate verifier independently compares every six-field row to that history.
Not a reversible contraction or a second gate execution.
"""
from math import comb
from pathlib import Path
import json,time
from verify import schedule,expected
H=Path(__file__).resolve().parent
p=(1<<1279)-1

def polys(d,p):
 out=[]
 for r in range(d+1):
  a=[0]*(r+2);a[-1]=1
  for j in range(r):
   for t,v in enumerate(out[j]):a[t]-=comb(r+1,j)*v
  out.append([v*pow(r+1,-1,p)%p for v in a])
 return out

def contraction(rows,sch,d,p):
 P=polys(d,p);child=[[0]*(d-i+1) for i in range(d+1)]
 for (n,b,B,h,br,nb),s in reversed(list(zip(rows,sch))):
  A=int(s['A']);np=[pow(n,j,p) for j in range(d+2)];hp=[pow(h,j,p) for j in range(d+1)]
  S=[sum(v*np[j] for j,v in enumerate(row))%p for row in P]
  F=[[0]*(d-i+1) for i in range(d+1)]
  for i in range(d+1):F[i][0]=S[i]
  for i in range(d):
   for j in range(1,d-i+1):
    F[i][j]=(S[i]*hp[j]-sum(comb(j,t)*v*child[t][ell] for t in range(j) for ell,v in enumerate(P[i]) if v))%p
  for i in range(d+1):
   for j in range(d-i,-1,-1):F[i][j]=sum(comb(j,t)*pow(A,j-t,p)*F[i+j-t][t] for t in range(j+1))%p
  for i in range(d+1):
   for j in range(d-i,-1,-1):F[i][j]=sum(comb(j,t)*pow(B,j-t,p)*F[i][t] for t in range(j+1))%p
  child=F
 return [child[i][1] for i in range(d)]

def main():
 g=json.loads((H/'geometry13Y.json').read_text());n,a,m,c=(int(g['geometry'][x]) for x in ('n','a','m','cut'));t=time.perf_counter();results=[]
 for q in g['queries']:
  b=int(q['b']);s=schedule(n,a,b,m,761);rows=expected(n,a,b,m,c,s);z=contraction(rows,s,8,p);y=[(int(k)-r)%p for k,r in zip(q['baseline'],z)];assert y==list(map(int,q['expected']));firstzero=next(i+1 for i,r in enumerate(rows) if r[3]==0);assert firstzero in (758,759);results.append(dict(b=str(b),first_zero=firstzero,residues=list(map(str,y))))
 out=dict(lanes=9,residues=72,seconds=time.perf_counter()-t,scope='conventional modular contraction of reference integer history, including zero padding; compared with archived Phase13Y results',results=results)
 (H/'receipt_contraction.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='results'})
if __name__=='__main__':main()
