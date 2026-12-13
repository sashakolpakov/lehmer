#include <cmath>
#include <algorithm>
#include <array>
#include <cstdlib>
#include <cstdio>
using namespace std;
int p,n,a[40]; double best=1;
using T= array<array<unsigned long long,32>,32>;
long long countLists=0;
void rec(int i,int lo,T const& t){
 if(i==n){
  countLists++;
  long double U=0;
  for(int x=0;x<p;x++){long long v=0;for(int j=0;j<=n;j++)v+=t[j][x]; U+=1.L*v*v;}
  U/=ldexp(1.L,2*n);
  for(int j=1;j<=n/2;j++){
   long double Z=0;long long C=0;
   for(int x=0;x<p;x++){Z+=1.L*t[j][x]*t[j][x];C+=t[j][x];}
   double ratio=Z/(1.L*C*C*U);
   if(ratio<best-1e-10){best=ratio;printf("%.10f n%d p%d r%d:",ratio,n,p,j);for(int k=0;k<n;k++)printf(" %d",a[k]);puts("");fflush(stdout);}
  }
  return;
 }
 for(int v=lo;v<p;v++){
  a[i]=v;
  T u=t;for(int j=0;j<=i;j++)for(int x=0;x<p;x++) u[j+1][(x+v)%p]+=t[j][x];
  rec(i+1,v,u);
 }
}
int main(int c,char**argv){p=atoi(argv[1]);n=atoi(argv[2]);T t={};t[0][0]=1;rec(0,0,t);printf("%lld lists min %.10f\n",countLists,best);}
