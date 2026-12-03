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
