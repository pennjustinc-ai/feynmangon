#include <gmpxx.h>
#include <vector>
#include <array>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <chrono>
#include <cstdint>
#include <algorithm>
#include <string>
using namespace std;using G=array<int,4>;using F=array<int,3>;using Z=mpz_class;using Clock=chrono::steady_clock;
void req(bool v,const char*s){if(!v)throw runtime_error(s);}
struct Template{int w,n;vector<G>g;Template(string p){ifstream f(p);int sz;req(bool(f>>w>>n>>sz),"template");g.resize(sz);for(auto &x:g)req(bool(f>>x[0]>>x[1]>>x[2]>>x[3]),"gate");}};
struct Machine{vector<uint8_t>s;uint64_t count=0;Machine(int n):s(2+2*n){s[1]=1;for(int i=0;i<n;i++)s[3+2*i]=1;}
 int rail(int i){return 2+2*i;}void f(int c,int a,int b){if(s[c])swap(s[a],s[b]);++count;}
 void cx(int a,int b){a=rail(a);b=rail(b);f(a,b,b+1);}void ccx(int a,int b,int t){a=rail(a);b=rail(b);t=rail(t);f(a,b,0);f(0,t,t+1);f(a,b,0);}
 void put(int a,int w,const Z&v){for(int j=0;j<w;j++){int r=rail(a+j);s[r]=mpz_tstbit(v.get_mpz_t(),j);s[r+1]=1-s[r];}}
 Z get(int a,int w){Z v=0;for(int j=0;j<w;j++)if(s[rail(a+j)])mpz_setbit(v.get_mpz_t(),j);return v;}
 void zero(int a,int w){for(int j=0;j<w;j++)req(!s[rail(a+j)]&&s[rail(a+j)+1],"dirty scratch");}
 void check(){req(!s[0]&&s[1],"constant");for(size_t i=2;i<s.size();i+=2)req(s[i]+s[i+1]==1,"dual rail");}
 vector<F> map(const Template&t,const vector<int>&ids){req((int)ids.size()==t.n,"mapping size");vector<F>v;v.reserve(3*t.g.size());for(auto g:t.g){int a=rail(ids[g[1]]);if(g[0]==0)v.push_back({1,a,a+1});else{int b=rail(ids[g[2]]);if(g[0]==1)v.push_back({a,b,b+1});else{int c=rail(ids[g[3]]);v.push_back({a,b,0});v.push_back({0,c,c+1});v.push_back({a,b,0});}}}for(auto g:v)req(g[0]!=g[1]&&g[0]!=g[2]&&g[1]!=g[2],"alias");return v;}
 void run(const vector<F>&v,bool rev){if(rev){for(auto i=v.rbegin();i!=v.rend();++i)f((*i)[0],(*i)[1],(*i)[2]);}else for(auto g:v)f(g[0],g[1],g[2]);}
};
vector<int> mapping(initializer_list<pair<int,int>> segs){vector<int>v;for(auto [a,n]:segs)for(int i=0;i<n;i++)v.push_back(a+i);return v;}
// All data-derived arithmetic is executed by Fredkin gates. Inputs are normalized
// (n,A,B,h) history, supplied externally; no input-derived moment values are supplied.
struct Op{int kind,a,b,d;}; // 0 add,1 subtract,2 multiply,3 half,4 copy
int main(int argc,char**argv){try{
 req(argc==2,"adder template");Template ma(argv[1]);int w=ma.w;Z p=(Z(1)<<w)-1;int depth;
 while(cin>>depth){req(depth>0&&depth<=1024,"depth");vector<array<Z,4>> vals(depth);for(auto &row:vals)for(auto &v:row){req(bool(cin>>v)&&v>=0&&v<p,"canonical input");}req(vals.back()[3]==0,"terminal history required");for(int i=0;i+1<depth;i++)req(vals[i][3]==vals[i+1][0]&&vals[i][3]>0,"history heights");
 int next=0;auto alloc=[&](){int a=next;next+=w;return a;};vector<array<int,4>> ins(depth);for(auto &row:ins)for(auto &a:row)a=alloc();int one=alloc(),zero=alloc();array<int,3> out{alloc(),alloc(),alloc()};int start=next;
 int mask=alloc(),scratch=next;next+=ma.n-2*w;int nodes=next;vector<Op>ops;
 auto op=[&](int kind,int a,int b=-1){int d=alloc();ops.push_back({kind,a,b,d});return d;};auto add=[&](int a,int b){return op(0,a,b);};auto sub=[&](int a,int b){return op(1,a,b);};auto mul=[&](int a,int b){return op(2,a,b);};auto half=[&](int a){return op(3,a);};auto twice=[&](int a){return add(a,a);};auto thrice=[&](int a){return add(twice(a),a);};
 array<int,3> cur{zero,zero,zero}; // scaled by six: [sum y, sum i*y, sum y^2]
 for(int i=depth-1;i>=0;i--){auto [n,A,B,h]=ins[i];int nm=sub(n,one),nn=mul(n,nm),s=thrice(nn),u=twice(thrice(n)),t=mul(nn,sub(twice(n),one));
  int g0=sub(mul(h,u),cur[0]);int g1=sub(mul(h,s),half(sub(cur[2],cur[0])));int g2=sub(sub(mul(h,mul(h,u)),cur[0]),twice(cur[1]));
  int As=mul(A,s),At=mul(A,t),Bu=mul(B,u),Bs=mul(B,s);
  int y=add(add(g0,As),Bu),xy=add(add(g1,At),Bs);
  int yy=add(add(g2,mul(A,add(At,twice(g1)))),mul(B,add(Bu,twice(add(g0,As)))));
  cur={y,xy,yy};
 }
 Machine m(next);for(int i=0;i<depth;i++)for(int j=0;j<4;j++)m.put(ins[i][j],w,vals[i][j]);m.put(one,w,1);auto orig=m.s;
 // Each node has a fresh target. All templates share a single scratch arena.
 vector<vector<F>> gates;gates.reserve(ops.size());for(auto o:ops){int source=o.kind==2?mask:o.b; if(o.kind==3)gates.emplace_back();else gates.push_back(m.map(ma,mapping({{o.d,w},{source,w},{scratch,ma.n-2*w}})));}
 auto cp=[&](int a,int d){for(int l=0;l<w;l++)m.cx(a+l,d+l);};
 auto exec=[&](size_t idx,bool rev){auto o=ops[idx];auto &ad=gates[idx];if(o.kind==3){for(int l=0;l<w;l++)m.cx(o.a+(l+1)%w,o.d+l);return;}
  if(o.kind<2){if(!rev){cp(o.a,o.d);m.run(ad,o.kind==1);}else{m.run(ad,o.kind==0);cp(o.a,o.d);}return;}
  auto stage=[&](int i,bool r){for(int l=0;l<w;l++){int x=o.a+(l+w-i)%w,y=o.b+i;if(x==y)m.cx(x,mask+l);else m.ccx(x,y,mask+l);}m.run(ad,r);for(int l=w-1;l>=0;l--){int x=o.a+(l+w-i)%w,y=o.b+i;if(x==y)m.cx(x,mask+l);else m.ccx(x,y,mask+l);}};
  if(!rev)for(int i=0;i<w;i++)stage(i,false);else for(int i=w-1;i>=0;i--)stage(i,true);
 };
 auto oracle=[&](){for(size_t i=0;i<ops.size();i++)exec(i,false);for(int j=0;j<3;j++)cp(cur[j],out[j]);for(size_t i=ops.size();i-->0;)exec(i,true);};
 auto ts=Clock::now();oracle();m.zero(start,next-start);m.check();vector<Z> result;for(auto x:out)result.push_back(m.get(x,w));for(int i=0;i<depth;i++)for(int j=0;j<4;j++)req(m.get(ins[i][j],w)==vals[i][j],"input changed");uint64_t g=m.count;oracle();req(m.s==orig&&m.count==2*g,"inverse");double seconds=chrono::duration<double>(Clock::now()-ts).count();int mult=0;for(auto o:ops)mult+=o.kind==2;cout<<"PASS "<<g<<" "<<m.count<<" "<<next<<" "<<ops.size()<<" "<<mult<<" "<<seconds;for(auto x:result)cout<<" "<<x;cout<<"\n"<<flush;
 }
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}return 0;}
