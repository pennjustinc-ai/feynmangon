#include <gmpxx.h>
#include <array>
#include <fstream>
#include <string>
#include <vector>
#include <iostream>
#include <stdexcept>
#include <chrono>
#include <algorithm>
#include <cstdint>
#include <map>
#include <tuple>
#include <functional>
using namespace std;using Z=mpz_class;using Clock=chrono::steady_clock;
void req(bool x,const char*s){if(!x)throw runtime_error(s);}
struct Machine{
 vector<uint8_t>s;uint64_t gates=0;int n=0;
 Machine():s{0,1}{}
 int alloc(int w){int a=n;n+=w;for(int i=0;i<w;i++){s.push_back(0);s.push_back(1);}return a;}
 int rail(int i){return 2+2*i;}
 void f(int c,int a,int b){if(s[c])swap(s[a],s[b]);gates++;}
 void X(int t){int r=rail(t);f(1,r,r+1);}
 void cx(int a,int b){int r=rail(b);f(rail(a),r,r+1);}
 void ccx(int a,int b,int t){int x=rail(a),y=rail(b),z=rail(t);f(x,y,0);f(0,z,z+1);f(x,y,0);}
 void put(int a,int w,const Z&v){req(v>=0&&v<(Z(1)<<w),"input width");for(int i=0;i<w;i++){s[rail(a+i)]=mpz_tstbit(v.get_mpz_t(),i);s[rail(a+i)+1]=1-s[rail(a+i)];}}
 Z get(int a,int w){Z v=0;for(int i=0;i<w;i++)if(s[rail(a+i)])mpz_setbit(v.get_mpz_t(),i);return v;}
 void check(){req(!s[0]&&s[1],"constant");for(int i=0;i<n;i++)req(s[rail(i)]+s[rail(i)+1]==1,"rail");}
 void zero(int a,int w){req(get(a,w)==0,"dirty ancilla");}
 void copy(int a,int b,int w){for(int i=0;i<w;i++)cx(a+i,b+i);}
 void maj(int a,int b,int c,bool rev){if(!rev){cx(a,b);cx(a,c);ccx(c,b,a);}else{ccx(c,b,a);cx(a,c);cx(a,b);}}
 void uma(int a,int b,int c,bool rev){if(!rev){ccx(c,b,a);cx(a,c);cx(c,b);}else{cx(c,b);cx(a,c);ccx(c,b,a);}}
 // In-place addition modulo 2^width. Arbitrary wire list for B; A contiguous.
 void add(int a,const vector<int>&b,int c,bool rev){int v=b.size();auto cr=[&](int i){return i?a+i-1:c;};if(!rev){for(int i=0;i<v;i++)maj(a+i,b[i],cr(i),false);for(int i=v-1;i>=0;i--)uma(a+i,b[i],cr(i),false);}else{for(int i=0;i<v;i++)uma(a+i,b[i],cr(i),true);for(int i=v-1;i>=0;i--)maj(a+i,b[i],cr(i),true);}}
 void ge(int a,const vector<int>&b,int c,int flag){int v=b.size();for(int i=0;i<v;i++)X(a+i);X(c);for(int i=0;i<v;i++)maj(a+i,b[i],i?a+i-1:c,false);cx(a+v-1,flag);for(int i=v-1;i>=0;i--)maj(a+i,b[i],i?a+i-1:c,true);X(c);for(int i=0;i<v;i++)X(a+i);}
 using F=array<int,3>;
 void run(const vector<F>&v,bool rev){if(rev){for(auto i=v.rbegin();i!=v.rend();++i)f((*i)[0],(*i)[1],(*i)[2]);}else for(auto g:v)f(g[0],g[1],g[2]);}
};
vector<int> seq(int a,int w){vector<int>v(w);for(int i=0;i<w;i++)v[i]=a+i;return v;}
struct Divider{
 Machine&m;int w,v,r,q,mask,carry,start,end;Divider(Machine&m,int w,int v):m(m),w(w),v(v){start=m.n;r=m.alloc(w+1);q=m.alloc(v);mask=m.alloc(w+1);carry=m.alloc(1);end=m.n;}
 // D must have a clean adjacent high padding bit, not part of caller's output.
 // Copy divisor into reusable padded register before all division stages.
 void core(int a,int d,int qo,int ro,int enable=-1){
  // Scratch mask used for controlled divisor; separate padded source allocated here as member below.
  m.copy(d,padbase,w);vector<int>b=seq(r,w+1);
  for(int j=v-1;j>=0;j--){rotate(b.rbegin(),b.rbegin()+1,b.rend());m.cx(a+j,b[0]);m.ge(padbase,b,carry,q+j);for(int i=0;i<w;i++)m.ccx(q+j,d+i,mask+i);m.add(mask,b,carry,true);for(int i=w-1;i>=0;i--)m.ccx(q+j,d+i,mask+i);}
  if(qo>=0)for(int i=0;i<v;i++)m.cx(q+i,qo+i);for(int i=0;i<w;i++){if(enable<0)m.cx(b[i],ro+i);else m.ccx(enable,b[i],ro+i);}
  for(int j=0;j<v;j++){for(int i=0;i<w;i++)m.ccx(q+j,d+i,mask+i);m.add(mask,b,carry,false);for(int i=w-1;i>=0;i--)m.ccx(q+j,d+i,mask+i);m.ge(padbase,b,carry,q+j);m.cx(a+j,b[0]);rotate(b.begin(),b.begin()+1,b.end());}
  m.copy(d,padbase,w);
 }
 int padbase;void finish_alloc(){padbase=m.alloc(w+1);end=m.n;}
};

using G=array<int,4>;using F=array<int,3>;
struct Template{int w,n;vector<G>g;Template(string p){ifstream f(p);int sz;req(bool(f>>w>>n>>sz),"template");g.resize(sz);for(auto &x:g)req(bool(f>>x[0]>>x[1]>>x[2]>>x[3]),"gate");}};
vector<int> mapping(initializer_list<pair<int,int>> segs){vector<int>v;for(auto [a,n]:segs)for(int i=0;i<n;i++)v.push_back(a+i);return v;}

vector<F> mapped(Machine&m,const Template&t,const vector<int>&ids){req((int)ids.size()==t.n,"mapping size");vector<F>v;v.reserve(3*t.g.size());for(auto g:t.g){int a=m.rail(ids[g[1]]);if(g[0]==0)v.push_back({1,a,a+1});else{int b=m.rail(ids[g[2]]);if(g[0]==1)v.push_back({a,b,b+1});else{int c=m.rail(ids[g[3]]);v.push_back({a,b,0});v.push_back({0,c,c+1});v.push_back({a,b,0});}}}for(auto g:v)req(g[0]!=g[1]&&g[0]!=g[2]&&g[1]!=g[2],"alias");return v;}
struct Floor {
 Machine&m;int w,A,B,ar,br,nm,one,prod,mask,qh,rh,child,mpad,carry;Divider small,wide;
 Floor(Machine&m,int w):m(m),w(w),A(m.alloc(w)),B(m.alloc(w)),ar(m.alloc(w+1)),br(m.alloc(w+1)),nm(m.alloc(w)),one(m.alloc(w+1)),prod(m.alloc(2*w)),mask(m.alloc(2*w)),qh(m.alloc(2*w)),rh(m.alloc(w)),child(m.alloc(w+1)),mpad(m.alloc(w+1)),carry(m.alloc(1)),small(m,w,w),wide(m,w,2*w){small.finish_alloc();wide.finish_alloc();}
 void core(array<int,4> in,int oo){auto [nb,ab,ib,im]=in;
  auto multiply=[&](bool rev){auto stage=[&](int i,bool inverse){for(int j=0;j<w;j++)m.ccx(nm+i,ar+j,mask+j);m.add(mask,seq(prod+i,2*w-i),carry,inverse);for(int j=w-1;j>=0;j--)m.ccx(nm+i,ar+j,mask+j);};if(!rev)for(int i=0;i<w;i++)stage(i,false);else for(int i=w-1;i>=0;i--)stage(i,true);};
  small.core(ab,im,A,ar);small.core(ib,im,B,br);
  m.copy(nb,nm,w);m.X(one);m.add(one,seq(nm,w),carry,true);m.X(one);
  multiply(false);m.copy(br,mask,w);m.add(mask,seq(prod,2*w),carry,false);m.copy(br,mask,w);
  wide.core(prod,im,qh,rh);
  m.copy(im,mpad,w);m.copy(mpad,child,w+1);m.add(br,seq(child,w+1),carry,true);m.add(ar,seq(child,w+1),carry,false);m.X(one);m.add(one,seq(child,w+1),carry,true);m.X(one);
  m.copy(A,oo,w);m.copy(B,oo+w,w);m.copy(ar,oo+2*w,w);m.copy(br,oo+3*w,w);m.copy(qh,oo+4*w,w);m.copy(child,oo+5*w,w+1);
  m.X(one);m.add(one,seq(child,w+1),carry,false);m.X(one);m.add(ar,seq(child,w+1),carry,true);m.add(br,seq(child,w+1),carry,false);m.copy(mpad,child,w+1);m.copy(im,mpad,w);
  wide.core(prod,im,qh,rh);m.copy(br,mask,w);m.add(mask,seq(prod,2*w),carry,true);m.copy(br,mask,w);multiply(true);
  m.X(one);m.add(one,seq(nm,w),carry,false);m.X(one);m.copy(nb,nm,w);small.core(ib,im,B,br);small.core(ab,im,A,ar);
 }
};

struct Op{int kind,a,b,d;};
int main(int argc,char**argv){try{
 req(argc==3,"adder template, public degree");Template ma(argv[1]);int w=ma.w,J=stoi(argv[2]),D=J+1;Z p=(Z(1)<<w)-1;int depth;
 req(J>=0&&J<=7,"supported restricted degree 0..7");
 auto mod=[&](Z x)->Z{x%=p;if(x<0)x+=p;return x;};
 auto choose=[](int n,int r)->Z{Z z;mpz_bin_uiui(z.get_mpz_t(),n,r);return z;};
 vector<vector<Z>> P(D+1,vector<Z>(D+2));P[0][1]=1;
 for(int r=1;r<=D;r++){Z den=r+1,inv;req(mpz_invert(inv.get_mpz_t(),den.get_mpz_t(),p.get_mpz_t())!=0,"power-sum denominator not invertible");P[r][r+1]=1;for(int j=0;j<r;j++)for(int u=1;u<=j+1;u++)P[r][u]-=choose(r+1,j)*P[j][u];for(auto &z:P[r])z=mod(z*inv);}
 vector<pair<int,int>> pairs;for(int t=0;t<=D;t++)for(int r=0;r<=t;r++)pairs.push_back({r,t-r});

 while(cin>>depth){req(depth>0&&depth<=1024,"depth");array<Z,5> vals;for(auto &v:vals)req(bool(cin>>v)&&v>=0&&v<p,"canonical input");req(vals[0]>0&&vals[3]>0&&vals[3]<=p/2&&vals[4]<=vals[3],"domain n>0, 0<m<=p/2, 0<=c<=m");
 Machine m;auto alloc=[&](){return m.alloc(w);};vector<array<int,4>> states(2*depth);for(auto &row:states)for(auto &a:row)a=alloc();int cutoff=alloc(), input_b=alloc();int one=alloc(),zero=alloc();vector<int> out(J+1);for(auto &o:out)o=alloc();int done=m.alloc(1);int start=m.n;
 // Persistent integer history: full floor outputs (A,B,ar,br,h,next offset).
 vector<int> hist(2*depth);for(auto &a:hist)a=m.alloc(6*w+1);Floor floor(m,w);int flag=m.alloc(1),flag2=m.alloc(1),both=m.alloc(1),chain=m.alloc(w); int offset_carry=m.alloc(1); Divider normalize(m,w,w);normalize.finish_alloc();
 auto ztest=[&](int src,int target=-1){if(target<0)target=flag;for(int j=0;j<w;j++)m.X(src+j);m.cx(src,chain);for(int j=1;j<w;j++)m.ccx(chain+j-1,src+j,chain+j);m.cx(chain+w-1,target);for(int j=w-1;j>=1;j--)m.ccx(chain+j-1,src+j,chain+j);m.cx(src,chain);for(int j=0;j<w;j++)m.X(src+j);};
 auto transfer=[&](int i){int h=hist[i]+4*w;ztest(h);m.X(flag);auto [n,a,b,mod]=states[i+1];m.copy(h,n,w);for(int j=0;j<w;j++){m.ccx(flag,states[i][3]+j,a+j);m.ccx(flag,hist[i]+5*w+j,b+j);m.ccx(flag,hist[i]+2*w+j,mod+j);}m.X(mod);m.cx(flag,mod);m.X(flag);ztest(h);};
 int mask=alloc(),scratch=m.alloc(ma.n-2*w);vector<Op>ops;
 // DAG construction depends only on public w, D and depth, never on input values.
 map<tuple<int,int,int>,int> memo;map<Z,int> constwire{{Z(0),zero},{Z(1),one}};map<int,Z> constval{{zero,0},{one,1}};
 auto constant=[&](Z c){c=mod(c);auto it=constwire.find(c);if(it!=constwire.end())return it->second;int d=alloc();constwire[c]=d;constval[d]=c;return d;};
 auto op=[&](int kind,int a,int b=-1){if(kind==0||kind==2)if(a>b)swap(a,b);auto k=make_tuple(kind,a,b);auto it=memo.find(k);if(it!=memo.end())return it->second;int d=alloc();ops.push_back({kind,a,b,d});memo[k]=d;return d;};
 auto add=[&](int a,int b){if(a==zero)return b;if(b==zero)return a;if(constval.count(a)&&constval.count(b))return constant(constval[a]+constval[b]);return op(0,a,b);};
 auto sub=[&](int a,int b){if(b==zero)return a;if(a==b)return zero;if(constval.count(a)&&constval.count(b))return constant(constval[a]-constval[b]);return op(1,a,b);};
 auto mul=[&](int a,int b){if(a==zero||b==zero)return zero;if(a==one)return b;if(b==one)return a;if(constval.count(a)&&constval.count(b))return constant(constval[a]*constval[b]);if(constval.count(a))swap(a,b);if(constval.count(b))return op(4,a,b);return op(2,a,b);};
 auto powlist=[&](int a,int e){vector<int> v(e+1,one);for(int j=1;j<=e;j++)v[j]=mul(v[j-1],a);return v;};
 vector<vector<vector<int>>> tables; vector<int> ps_root;
 for(int branch=0;branch<2;branch++){vector<vector<int>> cur(D+1,vector<int>(D+1,zero));
 for(int i=(branch+1)*depth-1;i>=branch*depth;i--){int n=states[i][0],A=hist[i],B=A+w,h=A+4*w;auto np=powlist(n,D+1),hp=powlist(h,D),ap=powlist(A,D),bp=powlist(B,D);
  vector<int> ps(D+1,zero);for(int r=0;r<=D;r++)for(int u=1;u<=r+1;u++)ps[r]=add(ps[r],mul(np[u],constant(P[r][u])));
  vector<vector<int>> z(D+1,vector<int>(D+1,zero)),next=z;
  for(auto [r,s]:pairs){if(s==0){z[r][s]=ps[r];continue;}int sum=zero;for(int v=0;v<s;v++)for(int u=1;u<=r+1;u++)sum=add(sum,mul(cur[v][u],constant(choose(s,v)*P[r][u])));z[r][s]=sub(mul(ps[r],hp[s]),sum);}
  vector<vector<int>> ab(D+1,vector<int>(D+1,zero));for(int j=0;j<=D;j++)for(int k=0;k+j<=D;k++)ab[j][k]=mul(ap[j],bp[k]);
  for(auto [r,s]:pairs){int sum=zero;for(int t=0;t<=s;t++)for(int j=0;j<=s-t;j++){int k=s-t-j;Z coef=choose(s,t)*choose(s-t,j);sum=add(sum,mul(mul(z[r+j][t],ab[j][k]),constant(coef)));}next[r][s]=sum;}cur=next;if(i==0)ps_root=ps;
 } tables.push_back(cur); }
 vector<int> answer;for(int j=0;j<=J;j++)answer.push_back(sub(add(ps_root[j],tables[0][j][1]),tables[1][j][1]));
 // Remove arithmetic nodes not needed by restricted outputs. Allocated wires remain for honest accounting.
 vector<bool> live(m.n,false);for(int a:answer)live[a]=true;vector<Op> used;for(size_t i=ops.size();i-->0;){auto o=ops[i];if(live[o.d]){used.push_back(o);live[o.a]=true;if(o.b>=0)live[o.b]=true;}}reverse(used.begin(),used.end());ops.swap(used);

 for(int j:{0,1,3})m.put(states[0][j],w,vals[j]);m.put(input_b,w,vals[2]);m.put(cutoff,w,vals[4]);for(auto [v,c]:constval)m.put(v,w,c);auto orig=m.s;
 vector<vector<F>> gates;gates.reserve(ops.size());for(auto o:ops){int source=(o.kind==2||o.kind==4)?mask:o.b;if(o.kind==3)gates.emplace_back();else gates.push_back(mapped(m,ma,mapping({{o.d,w},{source,w},{scratch,ma.n-2*w}})));}
 auto cp=[&](int a,int d){for(int l=0;l<w;l++)m.cx(a+l,d+l);};
 auto exec=[&](size_t idx,bool rev){auto o=ops[idx];auto &ad=gates[idx];if(o.kind==3){for(int l=0;l<w;l++)m.cx(o.a+(l+1)%w,o.d+l);return;}
  if(o.kind<2){if(!rev){cp(o.a,o.d);m.run(ad,o.kind==1);}else{m.run(ad,o.kind==0);cp(o.a,o.d);}return;}
  if(o.kind==4){Z c=constval.at(o.b);bool negative=c>p/2;if(negative)c=p-c;auto stage=[&](int i,bool r){for(int l=0;l<w;l++)m.cx(o.a+(l+w-i)%w,mask+l);m.run(ad,r!=negative);for(int l=w-1;l>=0;l--)m.cx(o.a+(l+w-i)%w,mask+l);};if(!rev){for(int i=0;i<w;i++)if(mpz_tstbit(c.get_mpz_t(),i))stage(i,false);}else{for(int i=w-1;i>=0;i--)if(mpz_tstbit(c.get_mpz_t(),i))stage(i,true);}return;}
  auto stage=[&](int i,bool r){for(int l=0;l<w;l++){int x=o.a+(l+w-i)%w,y=o.b+i;if(x==y)m.cx(x,mask+l);else m.ccx(x,y,mask+l);}m.run(ad,r);for(int l=w-1;l>=0;l--){int x=o.a+(l+w-i)%w,y=o.b+i;if(x==y)m.cx(x,mask+l);else m.ccx(x,y,mask+l);}};
  if(!rev)for(int i=0;i<w;i++)stage(i,false);else for(int i=w-1;i>=0;i--)stage(i,true);
 };

 uint64_t integer_g=0,contraction_g=0,transfer_g=0;
 // Reversible offset normalization and shifted offset generation, including c=0 and c=m.
 auto offsets=[&](bool rev){auto &s0=states[0];auto &s1=states[depth];if(!rev){normalize.core(input_b,s0[3],-1,s0[2]);for(int j:{0,1,2,3})m.copy(s0[j],s1[j],w);m.add(s0[3],seq(s1[2],w),offset_carry,false);m.add(cutoff,seq(s1[2],w),offset_carry,true);}else{m.add(cutoff,seq(s1[2],w),offset_carry,false);m.add(s0[3],seq(s1[2],w),offset_carry,true);for(int j:{0,1,2,3})m.copy(s0[j],s1[j],w);normalize.core(input_b,s0[3],-1,s0[2]);}};
 uint64_t offset_g=0;
 auto oracle=[&](){auto g=m.gates;offsets(false);offset_g+=m.gates-g;
 for(int i=0;i<2*depth;i++){g=m.gates;floor.core(states[i],hist[i]);integer_g+=m.gates-g;if((i+1)%depth){g=m.gates;transfer(i);transfer_g+=m.gates-g;}}
 g=m.gates;for(size_t i=0;i<ops.size();i++)exec(i,false);ztest(hist[depth-1]+4*w);ztest(hist.back()+4*w,flag2);m.ccx(flag,flag2,both);m.cx(both,done);for(int j=0;j<=J;j++)for(int l=0;l<w;l++)m.ccx(both,answer[j]+l,out[j]+l);m.ccx(flag,flag2,both);ztest(hist.back()+4*w,flag2);ztest(hist[depth-1]+4*w);for(size_t i=ops.size();i-->0;)exec(i,true);contraction_g+=m.gates-g;
 for(int i=2*depth-1;i>=0;i--){if((i+1)%depth){g=m.gates;transfer(i);transfer_g+=m.gates-g;}g=m.gates;floor.core(states[i],hist[i]);integer_g+=m.gates-g;}
 g=m.gates;offsets(true);offset_g+=m.gates-g;
 };
 auto ts=Clock::now();oracle();req(equal(m.s.begin()+m.rail(start),m.s.end(),orig.begin()+m.rail(start)),"dirty workspace");for(int i=1;i<2*depth;i++)for(int a:states[i])m.zero(a,w);m.check();for(int j:{0,1,3})req(m.get(states[0][j],w)==vals[j],"input changed");req(m.get(input_b,w)==vals[2]&&m.get(cutoff,w)==vals[4],"input changed");m.zero(states[0][2],w);vector<Z> result;for(auto a:out)result.push_back(m.get(a,w));Z complete=m.get(done,1);uint64_t g=m.gates,ig=integer_g,cg=contraction_g,tg=transfer_g;req(g==ig+cg+tg+offset_g,"accounting");oracle();req(m.s==orig&&m.gates==2*g,"inverse");double sec=chrono::duration<double>(Clock::now()-ts).count();cout<<"PASS "<<g<<" "<<m.gates<<" "<<m.n<<" "<<ig<<" "<<cg<<" "<<tg<<" "<<offset_g/2<<" "<<sec<<" "<<complete<<" "<<ops.size();for(auto x:result)cout<<" "<<x;cout<<"\n"<<flush;
 }
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}return 0;}
