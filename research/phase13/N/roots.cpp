// Randomized finite-field splitting for a promised squarefree split polynomial.
#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <stdexcept>
using Z=mpz_class;using Poly=std::vector<Z>;
Z p;gmp_randclass rng(gmp_randinit_default);
Z mod(const Z&x){Z r;mpz_mod(r.get_mpz_t(),x.get_mpz_t(),p.get_mpz_t());return r;}
void trim(Poly&a){while(!a.empty()&&a.back()==0)a.pop_back();}
Poly monic(Poly a){if(a.empty())return a;Z v;if(!mpz_invert(v.get_mpz_t(),a.back().get_mpz_t(),p.get_mpz_t()))throw std::runtime_error("inverse");for(auto&x:a)x=mod(x*v);return a;}
Poly rem(Poly a,const Poly&b){while(a.size()>=b.size()&&!a.empty()){size_t k=a.size()-b.size();Z c=mod(a.back());for(size_t j=0;j<b.size()-1;j++)a[k+j]=mod(a[k+j]-c*b[j]);a.pop_back();trim(a);}return a;}
Poly mul(const Poly&a,const Poly&b,const Poly&f){if(a.empty()||b.empty())return {};Poly v(a.size()+b.size()-1);for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++)mpz_addmul(v[i+j].get_mpz_t(),a[i].get_mpz_t(),b[j].get_mpz_t());for(auto&x:v)x=mod(x);trim(v);return rem(v,f);}
Poly gcdpoly(Poly a,Poly b){while(!b.empty()){b=monic(b);Poly c=rem(a,b);a=b;b=c;}return monic(a);}
Poly quotient(Poly a,const Poly&b){Poly v(a.size()-b.size()+1);while(a.size()>=b.size()){size_t k=a.size()-b.size();Z c=mod(a.back());v[k]=c;for(size_t j=0;j<b.size()-1;j++)a[k+j]=mod(a[k+j]-c*b[j]);a.pop_back();trim(a);}if(!a.empty())throw std::runtime_error("remainder");trim(v);return v;}
Poly power(Poly a,Z e,const Poly&f){Poly v{1};while(e>0){if(mpz_odd_p(e.get_mpz_t()))v=mul(v,a,f);e>>=1;if(e>0)a=mul(a,a,f);}return v;}
void split(const Poly&f){size_t d=f.size()-1;if(d==0)return;if(d==1){std::cout<<mod(-f[0])<<"\n";return;}for(int tries=0;tries<128;tries++){Poly a(d);for(auto&x:a)x=rng.get_z_range(p);trim(a);Poly b=power(a,(p-1)/2,f);if(b.empty())b={0};b[0]=mod(b[0]-1);trim(b);Poly g=gcdpoly(f,b);if(g.size()>1&&g.size()<f.size()){split(g);split(quotient(f,g));return;}}throw std::runtime_error("split retry cap");}
int main(){try{int d;std::cin>>p>>d;Poly f(d+1);for(int i=d;i>=0;i--)std::cin>>f[i];rng.seed(1311);split(monic(f));}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}}
