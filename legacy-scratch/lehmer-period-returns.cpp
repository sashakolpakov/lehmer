#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <unordered_map>
#include <vector>
using namespace std;
typedef array<int,10> V;
double t=1.17628081825991750654, w[201];
vector<int> pos;
int q,k,LIM=150000;
const int p[10]={1,1,0,-1,-1,-1,-1,-1,0,1};
struct Node{V v; int phase,parent,sgn;};
struct Hash{size_t operator()(V const&a)const{uint64_t h=0x781243ABCDEF7925; for(int x:a){h^=x+0xFEDFEDFEDABAB123ULL+(h<<7)+(h>>4);h*=0x76EF8E16D1ULL;}return h;}};
V mul(V u,int g){
 while(g--){
  int c=u[9];for(int i=9;i>0;i--)u[i]=u[i-1]-c*p[i];u[0]=-c;
 }
 return u;
}
int findret(int cap){
 vector<double> bound(k);
 vector<int> gap(k);
 for(int j=0;j<k;j++){gap[j]=(pos[j]-pos[(j+k-1)%k]+q)%q;double B=0; for(int i:pos){int dst=(pos[j]-i+q)%q;if(dst==0)dst=q;B+=1/w[dst];}bound[j]=B/(1-1/w[q]);}
 vector<Node> list;vector<unordered_map<V,int,Hash>> seen(k);
 V one{};one[0]=1;
 for(int j=0;j<k;j++)if(bound[j]+1e-10>=1){seen[j][one]=list.size();list.push_back({one,j,-1,1});}
 for(int at=0;at<(int)list.size()&&at<cap;at++){
  Node cur=list[at];int j=(cur.phase+k-1)%k;
  V a=mul(cur.v,gap[cur.phase]);double f=0;for(int i=0;i<10;i++)f+=a[i]*w[i];
  for(int e:{-1,0,1}){
   if(abs(f+e)>bound[j]+1e-8)continue;
   V b=a;b[0]+=e;
   if(b==V{}){
    vector<pair<int,int>> v;
    int r=0; if(e)v.push_back({r,e});
    int nxt=j,h=at;while(h>=0){auto &n=list[h];r+=gap[n.phase];if(n.sgn)v.push_back({r,n.sgn});nxt=n.phase;h=n.parent;}
    printf("RET q=%d P=",q);for(int x:pos)printf("%d,",x);printf(" phase=%d deg=%d nodes=%d coeff=",j,r,at+1);for(auto [idx,sgn]:v)printf("%d:%d,",idx,sgn);puts("");fflush(stdout);return 1;
   }
   if(seen[j].emplace(b,list.size()).second)list.push_back({b,j,at,e});
  }
 }
 printf("%s q=%d P=",list.size()<=cap?"CERT":"UNRES",q);for(int x:pos)printf("%d,",x);printf(" nodes=%d\n",(int)list.size());fflush(stdout);
 return list.size()<=cap?-1:0;
}
bool canonical(){
 uint64_t mask=0;for(int j:pos)mask|=1ULL<<j;
 for(int s=0;s<q;s++)for(int x:{1,-1}){
  uint64_t other=0;for(int j:pos)other|=1ULL<<((s+x*j+q)%q); if(other<mask)return false;
 }
 return true;
}
void rec(int i){
 if(pos.size()==k){ if(canonical())findret(LIM); return; }
 if(i>=q||pos.size()+q-i<k)return;
 pos.push_back(i);rec(i+1);pos.pop_back();rec(i+1);
}
int main(int argc,char**argv){
 q=atoi(argv[1]);k=atoi(argv[2]);LIM=atoi(argv[3]);
 for(int j=0;j<=200;j++)w[j]=pow(t,j);
 if(argc>4){ for(int i=4;i<argc;i++) pos.push_back(atoi(argv[i]));findret(LIM); }
 else{pos.push_back(0);rec(1);}
}
