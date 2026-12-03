#include "machine.hpp"
int bits(const Z&x){return max(1,(int)mpz_sizeinbase(x.get_mpz_t(),2));}
struct ConstDiv {
 Machine&m; int V,Q,d,r,q,mask,carry; Z D;
 ConstDiv(Machine&m,int V,int Q,Z D):m(m),V(V),Q(Q),D(D){req(D>0&&bits(D)<=V&&Q<=V,"div dimensions");d=m.alloc(V);r=m.alloc(V);q=m.alloc(Q);mask=m.alloc(V);carry=m.alloc(1);m.put(d,V,D);}
 // Quotient bits bounded by public maximum. High-slice comparison and subtraction.
 void oracle(int a,int qo,int ro,int R){m.copy(a,r,V);
  auto step=[&](int i,bool rev){if(bits(D)>V-i)return;auto b=seq(r+i,V-i);auto select=[&](){for(int j=0;j<V-i;j++)if(mpz_tstbit(D.get_mpz_t(),j))m.cx(q+i,mask+j);};
   if(!rev){m.ge(d,b,carry,q+i);select();m.add(mask,b,carry,true);select();}
   else{select();m.add(mask,b,carry,false);select();m.ge(d,b,carry,q+i);}};
  for(int i=Q-1;i>=0;i--)step(i,false);m.copy(q,qo,Q);if(ro>=0)m.copy(r,ro,R);
  for(int i=0;i<Q;i++)step(i,true);m.copy(a,r,V);
 }
 uint64_t count(int R){uint64_t g=2*V+Q+R;for(int i=0;i<Q;i++){int v=V-i;if(bits(D)>v)continue;int pop=0;for(int j=0;j<v;j++)pop+=mpz_tstbit(D.get_mpz_t(),j);g+=44ULL*v+6+4*pop;}return g;}
};
// Layer inputs n<=m and b<=public bound; inactive representation n=b=0.
struct Layer {
 Machine&m;Z a,mod,ar,A,bmax,nmax;int nw,bw,mw,hw,pw,qb;int n,b,hn,nb,B,br,nm,prod,one,carry,flag,chain,temp,C;ConstDiv *db,*dh;uint64_t forward=0;
 Layer(Machine&m,Z a,Z mod,Z nmax,Z bmax):m(m),a(a),mod(mod),ar(a%mod),A(a/mod),bmax(bmax),nmax(nmax){
  nw=bits(nmax);bw=max(bits(bmax),bits(mod));mw=bits(mod);hw=bits(ar);qb=bits(bmax/mod);Z pmax=ar*(nmax-1)+mod-1;pw=max({bits(pmax),mw,nw});
  n=m.alloc(nw);b=m.alloc(bw);hn=m.alloc(hw);nb=m.alloc(bits(mod+ar-1));B=m.alloc(qb);br=m.alloc(mw);nm=m.alloc(nw);prod=m.alloc(pw);one=m.alloc(nw);carry=m.alloc(1);flag=m.alloc(1);chain=m.alloc(max(nw,hw));temp=m.alloc(bits(mod+ar-1));C=m.alloc(bits(mod+ar-1));m.put(C,bits(mod+ar-1),mod+ar-1);db=new ConstDiv(m,bw,qb,mod);dh=new ConstDiv(m,pw,hw,mod);}
 void ztest(int src,int w){for(int j=0;j<w;j++)m.X(src+j);m.cx(src,chain);for(int j=1;j<w;j++)m.ccx(chain+j-1,src+j,chain+j);m.cx(chain+w-1,flag);for(int j=w-1;j>=1;j--)m.ccx(chain+j-1,src+j,chain+j);m.cx(src,chain);for(int j=0;j<w;j++)m.X(src+j);}
 void oracle(){int tw=bits(mod+ar-1);auto nmstep=[&](bool rev){ztest(n,nw);m.X(flag);m.cx(flag,one);m.add(one,seq(nm,nw),carry,rev);m.cx(flag,one);m.X(flag);ztest(n,nw);};
  // n-1 when active, 0 when inactive. Public ar multiplication via shift-adds.
  auto multiply=[&](bool rev){auto stage=[&](int j){int v=pw-j;req(v>=bits(nmax-1),"product width"); // pad nm into one temporary word, never read out of bounds
    // use prod high slice as destination, padded source stored in separate scratch below
    m.add(mulpad,seq(prod+j,v),carry,rev);};m.copy(nm,mulpad,min(nw,pw));if(!rev){for(int j=0;j<bits(ar);j++)if(mpz_tstbit(ar.get_mpz_t(),j))stage(j);}else{for(int j=bits(ar)-1;j>=0;j--)if(mpz_tstbit(ar.get_mpz_t(),j))stage(j);}m.copy(nm,mulpad,min(nw,pw));};
  db->oracle(b,Bwork,brwork,mw);m.copy(Bwork,B,qb);m.copy(brwork,br,mw);m.copy(n,nm,nw);nmstep(true);multiply(false);m.copy(brwork,brpad,mw);m.add(brpad,seq(prod,pw),carry,false);m.copy(brwork,brpad,mw);
  dh->oracle(prod,hwork,-1,0);m.copy(hwork,hn,hw);
  m.copy(C,temp,tw);m.copy(brwork,brchild,min(mw,tw));m.add(brchild,seq(temp,tw),carry,true);m.copy(brwork,brchild,min(mw,tw));ztest(hwork,hw);m.X(flag);for(int j=0;j<tw;j++)m.ccx(flag,temp+j,nb+j);m.X(flag);ztest(hwork,hw);m.copy(brwork,brchild,min(mw,tw));m.add(brchild,seq(temp,tw),carry,false);m.copy(brwork,brchild,min(mw,tw));m.copy(C,temp,tw);
  dh->oracle(prod,hwork,-1,0);m.copy(brwork,brpad,mw);m.add(brpad,seq(prod,pw),carry,true);m.copy(brwork,brpad,mw);multiply(true);nmstep(false);m.copy(n,nm,nw);
  db->oracle(b,Bwork,brwork,mw);
 }
 int mulpad,brpad,brchild,hwork,Bwork,brwork;void finish(){mulpad=m.alloc(pw);brpad=m.alloc(pw);brchild=m.alloc(bits(mod+ar-1));hwork=m.alloc(hw);Bwork=m.alloc(qb);brwork=m.alloc(mw);}
};
int main(){try{Z n,a,b,mod,cut;int budget;while(cin>>n>>a>>b>>mod>>cut>>budget){req(n>0&&n<=mod&&a>=0&&b>=0&&b<mod&&cut>=0&&cut<=mod&&budget>0,"domain");Machine m;vector<Layer*> L;Z aa=a,mm=mod,nn=n,bmax=b+mod;for(int i=0;i<budget;i++){L.push_back(new Layer(m,aa,mm,nn,bmax));L.back()->finish();Z r=aa%mm;if(r==0)break;nn=r;bmax=mm+r-1;aa=mm;mm=r;}auto l=L.front();int cw=bits(mod),ci=m.alloc(cw),cpad=m.alloc(l->bw),bc=m.alloc(l->bw),carry=m.alloc(1);m.put(l->n,l->nw,n);m.put(ci,cw,cut);m.put(bc,l->bw,b+mod);auto orig=m.s;
 auto offset=[&](bool rev){m.copy(ci,cpad,cw);if(!rev){m.copy(bc,l->b,l->bw);m.add(cpad,seq(l->b,l->bw),carry,true);}else{m.add(cpad,seq(l->b,l->bw),carry,false);m.copy(bc,l->b,l->bw);}m.copy(ci,cpad,cw);};
 auto transfer=[&](int i){auto x=L[i],y=L[i+1];req(x->hw==y->nw&&bits(x->mod+x->ar-1)<=y->bw,"width transfer");m.copy(x->hn,y->n,x->hw);m.copy(x->nb,y->b,bits(x->mod+x->ar-1));};
 auto ts=Clock::now();offset(false);vector<uint64_t> gs;for(int i=0;i<(int)L.size();i++){auto g=m.gates;L[i]->oracle();gs.push_back(m.gates-g);if(L.size()>100&&(i+1)%100==0)cerr<<"forward "<<i+1<<"/"<<L.size()<<" gates "<<m.gates<<"\n";if(i+1<(int)L.size())transfer(i);}m.check();vector<bool> allowed(m.n,false);auto allow=[&](int a,int w){for(int j=0;j<w;j++)allowed[a+j]=true;};for(auto x:L){allow(x->n,x->nw);allow(x->b,x->bw);allow(x->B,x->qb);allow(x->br,x->mw);allow(x->hn,x->hw);allow(x->nb,bits(x->mod+x->ar-1));}for(int j=0;j<m.n;j++)if(!allowed[j])req(m.s[m.rail(j)]==orig[m.rail(j)]&&m.s[m.rail(j)+1]==orig[m.rail(j)+1],"forward dirty workspace");uint64_t g=m.gates;vector<array<Z,4>> rows;for(auto x:L)rows.push_back({m.get(x->n,x->nw),m.get(x->b,x->bw),m.get(x->B,x->qb),m.get(x->hn,x->hw)}); // verify br and next b separately in output
 vector<array<Z,2>> rest;for(auto x:L)rest.push_back({m.get(x->br,x->mw),m.get(x->nb,bits(x->mod+x->ar-1))});
 for(int i=(int)L.size()-1;i>=0;i--){if(i+1<(int)L.size())transfer(i);L[i]->oracle();if(L.size()>100&&i%100==0)cerr<<"reverse "<<i<<" remaining gates "<<m.gates<<"\n";}offset(true);req(m.s==orig&&m.gates==2*g,"inverse");double sec=chrono::duration<double>(Clock::now()-ts).count();cout<<"PASS "<<L.size()<<" "<<g<<" "<<m.gates<<" "<<m.n<<" "<<sec<<"\n";for(int i=0;i<(int)L.size();i++){for(auto x:rows[i])cout<<x<<" ";for(auto x:rest[i])cout<<x<<" ";cout<<gs[i]<<"\n";}cout<<flush;for(auto x:L){delete x->db;delete x->dh;delete x;}}
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}return 0;}
