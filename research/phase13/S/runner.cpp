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
int main(int argc,char**argv){try{
 req(argc==3,"path/window");string path=argv[1];int win=stoi(argv[2]);req(win>=1&&win<=4,"window");ifstream par(path+"/params.txt");Z N,P,g,K,bi;int k,nb,kb,rb,w;req(bool(par>>N>>P>>k>>g>>K>>bi>>nb>>kb>>rb>>w),"params");int rows=2*k;
 Template div(path+"/div.txt"),ca(path+"/chartadd.txt"),wt(path+"/weight.txt"),ma(path+"/mersenne.txt");
 // Precompute only public chart constants. No address-dependent arithmetic here.
 vector<Z>cc(nb);cc[0]=bi;for(int i=1;i<nb;i++)cc[i]=(2*cc[i-1])%K;
 string mode;while(cin>>mode){int b,e;req(bool(cin>>b>>e)&&b>=1&&b<=w&&e>0,"width/events");req(mode=="observe"||mode=="chart","mode");
 vector<Z>addr(e),delta(e),initial(rows);for(auto&v:initial){req(bool(cin>>v)&&v>=0&&v<P,"initial");}Z lim=Z(1)<<(b-1);
 for(int i=0;i<e;i++)req(bool(cin>>addr[i]>>delta[i])&&addr[i]>=0&&addr[i]<N&&delta[i]>=-lim&&delta[i]<lim,"event domain");
 int sbase=0,abase=rows*w,dbase=abase+e*nb,begin=dbase+e*b;int next=begin;
 auto alloc=[&](int n){int a=next;next+=n;return a;};
 int quotient=alloc(nb),rem=alloc(rb),j=alloc(kb),label=alloc(w),mom=alloc(rows*w),mask=alloc(w);
 // Scratch arenas are reused, never retain write-derived state after an event.
 int scratch_len=max({div.n-2*nb-rb,ca.n-2*kb,wt.n-kb-w,ma.n-2*w});int scratch=alloc(scratch_len);
 // Table slot 1 aliases label; remaining slots are clean. No table is built for win=1.
 vector<int> table; if(win>1){for(int v=0;v<(1<<win);v++)table.push_back(v==1?label:alloc(w));}
 Machine m(next);for(int z=0;z<rows;z++)m.put(z*w,w,initial[z]);for(int z=0;z<e;z++){m.put(abase+z*nb,nb,addr[z]);Z v=delta[z];if(v<0)v+=Z(1)<<b;m.put(dbase+z*b,b,v);}auto orig=m.s;
 auto chartadder=m.map(ca,mapping({{j,kb},{mask,kb},{scratch,ca.n-2*kb}}));auto labeladder=m.map(ma,mapping({{label,w},{mask,w},{scratch,ma.n-2*w}}));
 auto weight=m.map(wt,mapping({{j,kb},{mom,w},{scratch,wt.n-kb-w}}));
 vector<vector<F>> outadds(rows),poweradds(rows);for(int t=0;t<rows;t++){outadds[t]=m.map(ma,mapping({{t*w,w},{mask,w},{scratch,ma.n-2*w}}));poweradds[t]=m.map(ma,mapping({{mom+t*w,w},{mask,w},{scratch,ma.n-2*w}}));}
 vector<vector<F>> divisions;for(int z=0;z<e;z++)divisions.push_back(m.map(div,mapping({{abase+z*nb,nb},{quotient,nb},{rem,rb},{scratch,div.n-2*nb-rb}})));
 auto cadd=[&](int control,const Z&c,int width,const vector<F>&a,bool rev){for(int l=0;l<width;l++)if(mpz_tstbit(c.get_mpz_t(),l))m.cx(control,mask+l);m.run(a,rev);for(int l=width-1;l>=0;l--)if(mpz_tstbit(c.get_mpz_t(),l))m.cx(control,mask+l);};
 auto chart=[&](int z,bool rev){if(!rev){m.run(divisions[z],false);for(int i=0;i<nb;i++)cadd(quotient+i,cc[i],kb,chartadder,false);for(int i=0;i<kb;i++)m.cx(j+i,label+i);for(int i=0;i<rb;i++)cadd(rem+i,Z(K<<i),w,labeladder,false);m.run(weight,false);}else{m.run(weight,true);for(int i=rb-1;i>=0;i--)cadd(rem+i,Z(K<<i),w,labeladder,true);for(int i=kb-1;i>=0;i--)m.cx(j+i,label+i);for(int i=nb-1;i>=0;i--)cadd(quotient+i,cc[i],kb,chartadder,true);m.run(divisions[z],true);}};
 auto mulstage=[&](int a,int ctrl,int shift,const vector<F>&ad,bool rev){for(int l=0;l<w;l++)m.ccx(ctrl,a+(l+w-shift)%w,mask+l);m.run(ad,rev);for(int l=w-1;l>=0;l--)m.ccx(ctrl,a+(l+w-shift)%w,mask+l);};
 vector<vector<F>> tableadds(table.size());for(int v=2;v<(int)table.size();v++)tableadds[v]=m.map(ma,mapping({{table[v],w},{label,w},{scratch,ma.n-2*w}}));
 auto tablebuild=[&](bool rev){if(win==1)return;if(!rev){for(int v=2;v<(int)table.size();v++){for(int l=0;l<w;l++)m.cx(table[v-1]+l,table[v]+l);m.run(tableadds[v],false);}}else{for(int v=(int)table.size()-1;v>=2;v--){m.run(tableadds[v],true);for(int l=w-1;l>=0;l--)m.cx(table[v-1]+l,table[v]+l);}}};
 // Route selected word into slot zero via a fixed binary tournament. Both rails swap.
 auto route=[&](int ctrl,int len,bool rev){auto level=[&](int j){for(int v=0;v<(1<<len);v+=(2<<j)){int a=table[v],b=table[v+(1<<j)];for(int l=0;l<w;l++){int x=m.rail(a+l),y=m.rail(b+l),c=m.rail(ctrl+j);m.f(c,x,y);m.f(c,x+1,y+1);}}};if(!rev){for(int j=0;j<len;j++)level(j);}else{for(int j=len-1;j>=0;j--)level(j);}};
 auto windowstage=[&](int ctrl,int shift,int len,const vector<F>&ad,bool rev){route(ctrl,len,false);for(int l=0;l<w;l++)m.cx(table[0]+(l+w-shift)%w,mask+l);m.run(ad,rev);for(int l=w-1;l>=0;l--)m.cx(table[0]+(l+w-shift)%w,mask+l);route(ctrl,len,true);};
 auto power=[&](int t,bool rev){if(win==1){if(!rev){for(int i=0;i<nb;i++)mulstage(mom+(t-1)*w,label+i,i,poweradds[t],false);}else{for(int i=nb-1;i>=0;i--)mulstage(mom+(t-1)*w,label+i,i,poweradds[t],true);}return;}
 // Multiplier is previous full-width moment; multiplicand is the shared label.
 if(!rev){for(int i=0;i<w;i+=win)windowstage(mom+(t-1)*w+i,i,min(win,w-i),poweradds[t],false);}else{for(int i=((w-1)/win)*win;i>=0;i-=win)windowstage(mom+(t-1)*w+i,i,min(win,w-i),poweradds[t],true);}};
 auto accum=[&](int z,int t,bool rev){if(!rev){for(int i=0;i<b;i++)mulstage(mom+t*w,dbase+z*b+i,i,outadds[t],i==b-1);}else{for(int i=b-1;i>=0;i--)mulstage(mom+t*w,dbase+z*b+i,i,outadds[t],i!=b-1);}};
 uint64_t cg=0,pg=0,ag=0,tg=0;double cs=0,ps=0,as=0,ts=0;vector<pair<Z,Z>>readouts;
 auto measure=[&](auto fn,uint64_t &gates,double &sec){auto t=Clock::now();auto c=m.count;fn();gates+=m.count-c;sec+=chrono::duration<double>(Clock::now()-t).count();};
 for(int z=0;z<e;z++){
  measure([&]{chart(z,false);},cg,cs);readouts.push_back({m.get(label,w),m.get(mom,w)});
  if(mode=="observe") {measure([&]{tablebuild(false);},tg,ts);measure([&]{for(int t=1;t<rows;t++)power(t,false);},pg,ps);measure([&]{for(int t=0;t<rows;t++)accum(z,t,false);},ag,as);measure([&]{for(int t=rows-1;t>=1;t--)power(t,true);},pg,ps);measure([&]{tablebuild(true);},tg,ts);}
  measure([&]{chart(z,true);},cg,cs);m.zero(begin,next-begin);m.check();
 }
 uint64_t forward=m.count;vector<Z>output(rows);for(int t=0;t<rows;t++)output[t]=m.get(t*w,w);
 for(int z=0;z<e;z++)req(m.get(abase+z*nb,nb)==addr[z],"address changed");
 auto ti=Clock::now();for(int z=e-1;z>=0;z--){chart(z,false);if(mode=="observe"){tablebuild(false);for(int t=1;t<rows;t++)power(t,false);for(int t=rows-1;t>=0;t--)accum(z,t,true);for(int t=rows-1;t>=1;t--)power(t,true);tablebuild(true);}chart(z,true);m.zero(begin,next-begin);}double inv=chrono::duration<double>(Clock::now()-ti).count();req(m.s==orig&&m.count==2*forward,"exact inverse");
 cout<<"PASS "<<forward<<" "<<m.count<<" "<<next<<" "<<m.s.size()<<" "<<cg<<" "<<pg<<" "<<ag<<" "<<tg<<" "<<cs<<" "<<ps<<" "<<as<<" "<<ts<<" "<<inv;for(auto v:output)cout<<" "<<v;for(auto [x,v]:readouts)cout<<" "<<x<<" "<<v;cout<<"\n"<<flush;
 }
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}return 0;}
