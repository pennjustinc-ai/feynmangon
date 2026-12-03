// GMP accelerator for weighted Euclidean floor moments, independently checked against Python.
#include <gmpxx.h>
#include <vector>
#include <iostream>
using Z=mpz_class;using Vec=std::vector<Z>;using Mat=std::vector<Vec>;
Z P;int D;std::vector<std::vector<unsigned long>> C;Mat pol;Vec inv;
Z mod(const Z& x){Z r;mpz_mod(r.get_mpz_t(),x.get_mpz_t(),P.get_mpz_t());return r;}
Z fd(const Z&a,const Z&b){Z x;mpz_fdiv_q(x.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());return x;}
Vec powers(Z x,int d){Vec z(d+1,1);x=mod(x);for(int i=1;i<=d;i++)z[i]=mod(z[i-1]*x);return z;}
Vec sums(const Z& n){Vec s(D+1);Vec np=powers(n,D+1);for(int j=0;j<=D;j++){Z a=np[j+1];for(int t=0;t<j;t++)a-=C[j+1][t]*s[t];s[j]=mod(a*inv[j+1]);}return s;}
void init(){C.assign(D+2,std::vector<unsigned long>(D+2,0));for(int i=0;i<=D+1;i++){C[i][0]=C[i][i]=1;for(int j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}inv.resize(D+2);for(int i=1;i<=D+1;i++){Z x=i;mpz_invert(inv[i].get_mpz_t(),x.get_mpz_t(),P.get_mpz_t());}pol.clear();for(int i=0;i<=D;i++){Vec a(i+2);a.back()=1;for(int j=0;j<i;j++)for(size_t t=0;t<pol[j].size();t++)a[t]-=C[i+1][j]*pol[j][t];for(auto &x:a)x=mod(x*inv[i+1]);pol.push_back(a);}}
struct Step{Z n,A,B,h;};
Vec floor_weighted(Z n,Z a,Z b,Z m){std::vector<Step> stack;while(true){Z A=fd(a,m),B=fd(b,m);a-=A*m;b-=B*m;Z h=0;if(n!=0)h=fd(a*(n-1)+b,m);stack.push_back({n,mod(A),mod(B),h});if(h==0)break;Z old=m;m=a;n=h;b=old-b+a-1;a=old;}
Mat F;while(!stack.empty()){auto s=stack.back();stack.pop_back();Vec ss=sums(s.n),hp=powers(s.h,D),ap=powers(s.A,D),bp=powers(s.B,D);Mat G(D+1,Vec(D+1));for(int i=0;i<=D;i++)G[i][0]=ss[i];if(s.h!=0)for(int i=0;i<D;i++){
  Vec contracted(D-i);
  for(int t=0;t<D-i;t++){Z z=0;for(int l=0;l<=i+1;l++)if(pol[i][l]!=0)z+=pol[i][l]*F[t][l];contracted[t]=mod(z);}
  for(int j=1;j<=D-i;j++){Z z=0;for(int t=0;t<j;t++)z+=C[j][t]*contracted[t];G[i][j]=mod(hp[j]*ss[i]-z);}
}if(s.A!=0)for(int i=0;i<=D;i++)for(int j=D-i;j>=0;j--){Z z=0;for(int t=0;t<=j;t++)z+=C[j][t]*ap[j-t]*G[i+j-t][t];G[i][j]=mod(z);}if(s.B!=0)for(int i=0;i<=D;i++)for(int j=D-i;j>=0;j--){Z z=0;for(int t=0;t<=j;t++)z+=C[j][t]*bp[j-t]*G[i][t];G[i][j]=mod(z);}F.swap(G);}Vec out(D);for(int i=0;i<D;i++)out[i]=F[i][1];return out;}
int main(){if(!(std::cin>>P>>D)||D<1||D>32)return 1;init();Z n,a,b,m,cut;int mode;while(std::cin>>mode>>n>>a>>b>>m>>cut){Vec s(D);if(mode==1){s=floor_weighted(n,a,b,m);}else if(mode==0){if(cut!=0){s=sums(n);if(cut!=m){Vec lo=floor_weighted(n,a,b,m),hi=floor_weighted(n,a,b+m-cut,m);for(int i=0;i<D;i++)s[i]=mod(s[i]+lo[i]-hi[i]);}}}else return 2;for(int i=0;i<D;i++)std::cout<<s[i]<<"\n";}return 0;}
