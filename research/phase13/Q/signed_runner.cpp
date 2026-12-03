// Every arithmetic transition is executed by physical dual-rail Fredkin truth tables.
// GMP is used only for parsing and independent expected-value checks, never execution.
#include <gmpxx.h>
#include <vector>
#include <array>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <chrono>
#include <cstdint>
#include <algorithm>
using namespace std;
using Gate=array<int,4>;using F=array<int,3>;using Clock=chrono::steady_clock;
void require(bool b,const char* msg){if(!b)throw runtime_error(msg);}
struct Machine{
 vector<uint8_t> s;uint64_t gates=0;
 explicit Machine(int n):s(2+2*n){s[1]=1;for(int i=0;i<n;i++)s[3+2*i]=1;}
 int rail(int i){return 2+2*i;}
 void put(int base,int w,const mpz_class& x){for(int j=0;j<w;j++){int a=rail(base+j);s[a]=mpz_tstbit(x.get_mpz_t(),j);s[a+1]=1-s[a];}}
 mpz_class get(int base,int w){mpz_class x=0;for(int j=0;j<w;j++)if(s[rail(base+j)])mpz_setbit(x.get_mpz_t(),j);return x;}
 void gate(const F& g){if(s[g[0]])swap(s[g[1]],s[g[2]]);gates++;}
 void andxor(int a,int b,int t){a=rail(a);b=rail(b);t=rail(t);gate({a,b,0});gate({0,t,t+1});gate({a,b,0});}
 void check(){require(s[0]==0&&s[1]==1,"constants");for(size_t i=2;i<s.size();i+=2)require(s[i]+s[i+1]==1,"dual rails");}
 void zero(int base,int len){for(int j=0;j<len;j++)require(s[rail(base+j)]==0&&s[rail(base+j)+1]==1,"dirty ancilla");}
 vector<F> map(const vector<Gate>& gs,const vector<int>& ids){vector<F> out;out.reserve(3*gs.size());for(auto g:gs){int a=rail(ids[g[1]]);if(g[0]==0)out.push_back({1,a,a+1});else {int b=rail(ids[g[2]]);if(g[0]==1)out.push_back({a,b,b+1});else {int t=rail(ids[g[3]]);out.push_back({a,b,0});out.push_back({0,t,t+1});out.push_back({a,b,0});}}}for(auto g:out)require(g[0]!=g[1]&&g[0]!=g[2]&&g[1]!=g[2],"gate alias");return out;}
 void run(const vector<F>& gs,bool rev){if(!rev){for(auto g:gs)gate(g);}else for(auto it=gs.rbegin();it!=gs.rend();++it)gate(*it);}
};
int main(int argc,char**argv){try{
 require(argc==2,"template path");ifstream in(argv[1]);int w,n,ng;require(bool(in>>w>>n>>ng),"template header");vector<Gate> gs(ng);for(auto &g:gs)require(bool(in>>g[0]>>g[1]>>g[2]>>g[3]),"template gate");
 mpz_class p=(mpz_class(1)<<w)-1;string mode;
 auto valid=[&](const mpz_class& v){require(v>=0&&v<p,"noncanonical input");};
 while(cin>>mode){
 if(mode=="add"){
  mpz_class x,y;require(bool(cin>>x>>y),"add input");valid(x);valid(y);Machine m(n);m.put(0,w,x);m.put(w,w,y);auto initial=m.s;vector<int> ids(n);for(int i=0;i<n;i++)ids[i]=i;auto gates=m.map(gs,ids);
  auto t=Clock::now();m.run(gates,false);double sec=chrono::duration<double>(Clock::now()-t).count();m.check();m.zero(2*w,n-2*w);require(m.get(0,w)==(x+y)%p&&m.get(w,w)==y,"addition mismatch");uint64_t count=m.gates;
  t=Clock::now();m.run(gates,true);double inv=chrono::duration<double>(Clock::now()-t).count();require(m.s==initial,"addition inverse");cout<<"PASS add "<<count<<" "<<m.gates<<" "<<n<<" "<<m.s.size()<<" "<<sec<<" "<<inv<<"\n"<<flush;
 }else if(mode=="batch"||mode=="stream"){
  int bwidth;require(bool(cin>>bwidth)&&bwidth>=1&&bwidth<=w,"signed bit width");
  int rows,events=1;require(bool(cin>>rows)&&rows>0,"row count");if(mode=="stream")require(bool(cin>>events)&&events>0,"event count");
  vector<mpz_class> x(rows),b(events),a(rows*events);
  if(mode=="batch"){require(bool(cin>>b[0]),"multiplier");for(int j=0;j<rows;j++)require(bool(cin>>x[j]>>a[j]),"row input");}
  else {for(auto &v:x)require(bool(cin>>v),"initial accumulator");for(int e=0;e<events;e++){require(bool(cin>>b[e]),"stream multiplier");for(int j=0;j<rows;j++)require(bool(cin>>a[e*rows+j]),"stream weights");}}
  for(auto v:x)valid(v);for(auto v:b){mpz_class limit=mpz_class(1)<<(bwidth-1);require(v>=-limit&&v<limit,"signed increment overflow");}for(auto v:a)valid(v);
  // [S rows][all A rows][all B][mask Y][adder Z+work]; preserve inputs across entire stream.
  int abase=rows*w,bbase=abase+events*rows*w,mask=bbase+events*bwidth,work=mask+w,total=work+(n-2*w);Machine m(total);
  for(int e=0;e<events;e++){mpz_class encoded=b[e];if(encoded<0)encoded+=mpz_class(1)<<bwidth;m.put(bbase+e*bwidth,bwidth,encoded);}
  for(int j=0;j<rows;j++)m.put(j*w,w,x[j]);for(int j=0;j<rows*events;j++)m.put(abase+j*w,w,a[j]);auto initial=m.s;
  vector<vector<F>> tables(rows);for(int j=0;j<rows;j++){vector<int> ids(n);for(int i=0;i<w;i++){ids[i]=j*w+i;ids[w+i]=mask+i;}for(int i=2*w;i<n;i++)ids[i]=work+i-2*w;tables[j]=m.map(gs,ids);}
  auto stage=[&](int e,int j,int i,bool rev){int bb=bbase+e*bwidth+i,aa=abase+(e*rows+j)*w;for(int l=0;l<w;l++)m.andxor(bb,aa+(l+w-i)%w,mask+l);m.run(tables[j],rev!=(i==bwidth-1));for(int l=w-1;l>=0;l--)m.andxor(bb,aa+(l+w-i)%w,mask+l);m.zero(mask,total-mask);};
  auto t=Clock::now();for(int e=0;e<events;e++)for(int j=0;j<rows;j++)for(int i=0;i<bwidth;i++)stage(e,j,i,false);double sec=chrono::duration<double>(Clock::now()-t).count();m.check();
  for(int j=0;j<rows;j++){mpz_class want=x[j];for(int e=0;e<events;e++)want+=a[e*rows+j]*b[e];mpz_class canonical;mpz_mod(canonical.get_mpz_t(),want.get_mpz_t(),p.get_mpz_t());require(m.get(j*w,w)==canonical,"product accumulation mismatch");}
  for(int j=0;j<rows*events;j++)require(m.get(abase+j*w,w)==a[j],"weight changed");for(int e=0;e<events;e++){mpz_class encoded=b[e];if(encoded<0)encoded+=mpz_class(1)<<bwidth;require(m.get(bbase+e*bwidth,bwidth)==encoded,"increment changed");}
  uint64_t count=m.gates;vector<mpz_class> result(rows);for(int j=0;j<rows;j++)result[j]=m.get(j*w,w);
  t=Clock::now();for(int e=events-1;e>=0;e--)for(int j=rows-1;j>=0;j--)for(int i=bwidth-1;i>=0;i--)stage(e,j,i,true);double inv=chrono::duration<double>(Clock::now()-t).count();require(m.s==initial,"full inverse mismatch");cout<<"PASS "<<mode<<" "<<count<<" "<<m.gates<<" "<<total<<" "<<m.s.size()<<" "<<sec<<" "<<inv;for(auto &v:result)cout<<" "<<v;cout<<"\n"<<flush;
 }else throw runtime_error("unknown mode");
 }return 0;
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}}
