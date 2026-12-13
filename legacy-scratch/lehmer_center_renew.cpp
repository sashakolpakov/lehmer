#include <array>
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <algorithm>
using V=std::array<double,13>;
struct Step{int u=-1,w=-1;}; Step rows[4][13];
V move_bits(const V &v,int key) {
  V w{};
  for(int i=0;i<13;i++){auto t=rows[key][i];if(t.u>=0)w[t.u]+=v[i];if(t.w>=0)w[t.w]+=v[i];}
  return w;
}
double calc(int n,int mask,int J,int rounds){
  V v{};v[12]=1;double last=0;
  for(int t=0;t<rounds;t++){
   for(int j=0;j<n;j++) v=move_bits(v,((mask>>j)&1)+2*((J>>j)&1));
   double scale=0;for(auto w:v)scale+=w;if(scale<1e-25)return 0;
   last=log2(scale);for(auto &w:v)w/=scale;
  }
  return last/n;
}
int main(int argc,char**argv) {
 for(int key=0;key<4;key++)for(int i=0;i<13;i++){
  int influx=(i==0||i==11);
  for(int c=0;c<=int(i>=11);c++){
   int o=(key&1)+influx-c;
   if(o!=0&&(o!=1||key>=2))continue;
   (c?rows[key][i].w:rows[key][i].u)=c?0:std::min(12,i+1);
  }
 }
 int n=atoi(argv[1]),J=atoi(argv[2]);double best=0;int arg=0;
 for(int B=0;B<(1<<n);B++) {
  if(B&J)continue;
  double coarse=calc(n,B,J,14);
  if(coarse+1e-4<best)continue;
  double d=calc(n,B,J,150);
  if(d>best){best=d;arg=B;}
 }
 printf("n %d J %d B %d h %.12f\n",n,J,arg,best);
}
