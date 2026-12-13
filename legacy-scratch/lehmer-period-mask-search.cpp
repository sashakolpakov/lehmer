#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
double tau=1.17628081825991750654, w[400];
int k, q, winners, sites[40], maxfound=0;
long long leaves=0;
double best=0;
vector<double> sums[40];
void rec(int m, int last, double diameter, double gap){
 if(m==k){
   ++leaves;
   double score=(w[q]-1)*gap/diameter;
   if(score>best){best=score;if(score>1+1e-8){printf("WIN %d/%d=%.9f score %.8g [",k,q,(double)k/q,score);for(int i=0;i<k;i++)printf("%s%d",i?",":"",sites[i]);printf("]\n");fflush(stdout);winners++;}}
   return;
 }
 auto &a=sums[m],&b=sums[m+1];
 for(int j=last+1;j<=q-(k-m);j++){
   double D=diameter+w[j], g=gap;
   if(D>=g*(w[q]-1)/max(.70,best)) break;
   double lower=D;for(int h=1;h<k-m;h++)lower+=w[j+h]; 
   if(lower>=g*(w[q]-1)/max(.70,best)) break;
   size_t h1=0,h2=0,l=0;
   while(h1<a.size()||h2<a.size()){
     b[l]=(h2==a.size()||(h1<a.size()&&a[h1]<a[h2]+w[j]))?a[h1++]:a[h2++]+w[j];
     if(l>0)g=min(g,b[l]-b[l-1]);l++;
   }
   if(lower>=g*(w[q]-1)/max(.70,best))continue;
   sites[m]=j;rec(m+1,j,D,g);
 }
}
int main(int argc,char**argv){
 int first=atoi(argv[1]),last=atoi(argv[2]);
 for(int i=0;i<400;i++)w[i]=pow(tau,i);
 for(k=first;k<=last;k++){
   q=(9*k-1)/2;
   if ((double)k/q>=log(tau)/log(2))continue;
   for(int m=1;m<=k;m++)sums[m].resize(1<<m);
   sums[1][0]=0;sums[1][1]=1;sites[0]=0;best=0;leaves=0;winners=0;
   rec(1,0,1,1);
   printf("best k%d q%d %.8g n%lld\n",k,q,best,leaves);fflush(stdout);
 }
}
