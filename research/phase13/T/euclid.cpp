#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <stdexcept>
#include <chrono>
#include <algorithm>
#include <cstdint>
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
int main(){try{string mode;while(cin>>mode){int w,v,depth;cin>>w>>v>>depth;req(w>=1&&v>=1&&depth>=0,"width");Z a,b;cin>>a>>b;Machine m;int aa=m.alloc(v),bb=m.alloc(w);m.put(aa,v,a);m.put(bb,w,b);vector<int> rs,qs;int out=-1,rem=-1,term=-1;
 if(mode=="div"){req(b!=0||v<=w,"wide zero divisor unsupported");out=m.alloc(v);rem=m.alloc(w);Z initq,initr;cin>>initq>>initr;m.put(out,v,initq);m.put(rem,w,initr);Divider d(m,w,v);d.finish_alloc();auto orig=m.s;auto st=Clock::now();d.core(aa,bb,out,rem);m.zero(d.start,d.end-d.start);m.check();req(m.get(aa,v)==a&&m.get(bb,w)==b,"div input");Z q=m.get(out,v),r=m.get(rem,w);uint64_t g=m.gates;d.core(aa,bb,out,rem);req(m.s==orig&&m.gates==2*g,"div inverse");double elapsed=chrono::duration<double>(Clock::now()-st).count();cout<<"PASS "<<g<<" "<<m.gates<<" "<<m.n<<" "<<elapsed<<" "<<q<<" "<<r<<"\n"<<flush;
 }else if(mode=="floor"){
 // Inputs n,a,b,m are unsigned w-bit; n,m positive. a,b read above as n,a.
 req(v==w&&a>0,"floor n");Z bv,mv;cin>>bv>>mv;req(mv>0,"floor modulus");int nb=aa,ab=bb,ib=m.alloc(w),im=m.alloc(w);m.put(ib,w,bv);m.put(im,w,mv);
 // Six output words: quotient a/m, quotient b/m, reduced a,b, height h, next offset (w+1 bits).
 int oo=m.alloc(6*w+1);int work=m.n;int A=m.alloc(w),B=m.alloc(w),ar=m.alloc(w+1),br=m.alloc(w+1),nm=m.alloc(w),one=m.alloc(w+1),prod=m.alloc(2*w),mask=m.alloc(2*w),qh=m.alloc(2*w),rh=m.alloc(w),child=m.alloc(w+1),mpad=m.alloc(w+1),carry=m.alloc(1);
 Divider small(m,w,w);small.finish_alloc();Divider wide(m,w,2*w);wide.finish_alloc();auto orig=m.s;
 auto multiply=[&](bool rev){auto stage=[&](int i,bool inverse){for(int j=0;j<w;j++)m.ccx(nm+i,ar+j,mask+j);m.add(mask,seq(prod+i,2*w-i),carry,inverse);for(int j=w-1;j>=0;j--)m.ccx(nm+i,ar+j,mask+j);};if(!rev)for(int i=0;i<w;i++)stage(i,false);else for(int i=w-1;i>=0;i--)stage(i,true);};
 auto oracle=[&](){
  small.core(ab,im,A,ar);small.core(ib,im,B,br);
  m.copy(nb,nm,w);m.X(one);m.add(one,seq(nm,w),carry,true);m.X(one);
  multiply(false);m.copy(br,mask,w);m.add(mask,seq(prod,2*w),carry,false);m.copy(br,mask,w);
  wide.core(prod,im,qh,rh);m.zero(qh+w,w);
  m.copy(im,mpad,w);m.copy(mpad,child,w+1);m.add(br,seq(child,w+1),carry,true);m.add(ar,seq(child,w+1),carry,false);m.X(one);m.add(one,seq(child,w+1),carry,true);m.X(one);
  m.copy(A,oo,w);m.copy(B,oo+w,w);m.copy(ar,oo+2*w,w);m.copy(br,oo+3*w,w);m.copy(qh,oo+4*w,w);m.copy(child,oo+5*w,w+1);
  m.X(one);m.add(one,seq(child,w+1),carry,false);m.X(one);m.add(ar,seq(child,w+1),carry,true);m.add(br,seq(child,w+1),carry,false);m.copy(mpad,child,w+1);m.copy(im,mpad,w);
  wide.core(prod,im,qh,rh);m.copy(br,mask,w);m.add(mask,seq(prod,2*w),carry,true);m.copy(br,mask,w);multiply(true);
  m.X(one);m.add(one,seq(nm,w),carry,false);m.X(one);m.copy(nb,nm,w);small.core(ib,im,B,br);small.core(ab,im,A,ar);
 };
 auto st=Clock::now();oracle();m.zero(work,m.n-work);m.check();req(m.get(nb,w)==a&&m.get(ab,w)==b&&m.get(ib,w)==bv&&m.get(im,w)==mv,"floor input");vector<Z>res;for(int j=0;j<6;j++)res.push_back(m.get(oo+j*w,w+(j==5)));uint64_t g=m.gates;oracle();req(m.s==orig&&m.gates==2*g,"floor inverse");double elapsed=chrono::duration<double>(Clock::now()-st).count();cout<<"PASS "<<g<<" "<<m.gates<<" "<<m.n<<" "<<elapsed;for(auto x:res)cout<<" "<<x;cout<<"\n"<<flush;
 }else if(mode=="euclid"){
 req(v==w&&depth>=1,"euclid params");rs={aa,bb};for(int i=0;i<depth;i++){rs.push_back(m.alloc(w));}out=m.alloc(w);term=m.alloc(1);Divider d(m,w,w);d.finish_alloc();int flag=m.alloc(1),chain=m.alloc(w);auto orig=m.s;
 // zero test XOR flag, using AND chain of negated source bits.
 auto ztest=[&](int src){for(int j=0;j<w;j++)m.X(src+j);m.cx(src,chain);for(int j=1;j<w;j++)m.ccx(chain+j-1,src+j,chain+j);m.cx(chain+w-1,flag);for(int j=w-1;j>=1;j--)m.ccx(chain+j-1,src+j,chain+j);m.cx(src,chain);for(int j=0;j<w;j++)m.X(src+j);};
 auto step=[&](int i){ztest(rs[i+1]);m.X(flag);d.core(rs[i],rs[i+1],-1,rs[i+2],flag);m.X(flag);ztest(rs[i+1]);};
 // Each stage XORs the next remainder, or zero when the divisor is zero.
 auto st=Clock::now();auto oracle=[&](){for(int i=0;i<depth;i++)step(i);for(int i=0;i<=depth;i++){ztest(rs[i+1]);for(int j=0;j<w;j++)m.ccx(flag,rs[i]+j,out+j);ztest(rs[i+1]);}ztest(rs[depth+1]);m.cx(flag,term);ztest(rs[depth+1]);for(int i=depth-1;i>=0;i--)step(i);};
 oracle();Z gcd=m.get(out,w);int done=m.get(term,1).get_ui();m.zero(rs[2],out-rs[2]);m.zero(d.start,m.n-d.start);m.check();req(m.get(aa,w)==a&&m.get(bb,w)==b,"euclid input");uint64_t g=m.gates;oracle();req(m.s==orig&&m.gates==2*g,"euclid inverse");double elapsed=chrono::duration<double>(Clock::now()-st).count();cout<<"PASS "<<g<<" "<<m.gates<<" "<<m.n<<" "<<elapsed<<" "<<gcd<<" "<<done<<"\n"<<flush;
 }else throw runtime_error("mode");}}catch(exception&e){cerr<<e.what()<<"\n";return 1;}return 0;}
