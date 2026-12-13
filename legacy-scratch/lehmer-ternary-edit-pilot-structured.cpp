#include <vector>
#include <cstdio>
#include <array>
#include <random>
#include <algorithm>
#include <cstdlib>
using namespace std;
int main(int argc,char**argv) {
 int mask=atoi(argv[1]), K=atoi(argv[2]), n=atoi(argv[3]);vector<int>P;
 if(mask==10)P={1,1,0,-1,-1,-1,-1,-1,0,1,1};else if(mask==3)P={-1,-1,0,1};else if(mask==2)P={-1,-1,1};else if(mask==6)P={1,0,-1,-1,-1,0,1};else return 1;int d=P.size()-1;
 int b=2*K+1, states=1;for(int i=0;i<d;i++)states*=b;int z=(states-1)/2;
 vector<array<int,3>> adj(states),rev(states);for(auto& a:adj)a.fill(-1);for(auto& a:rev)a.fill(-1);
 for(int s=0;s<states;s++){int i=s,carry=0;for(int j=1;j<=d;j++){carry+=(i%b-K)*P[j];i/=b;}
 for(int e=-1;e<=1;e++){int next=(e-carry)*P[0];if(abs(next)<=K){int t=((s*b)%states)+next+K;adj[s][e+1]=t;rev[t][e+1]=s;}}}
 auto reach=[&](auto const &a){vector<bool> d1(states);vector<int> ll={z};d1[z]=1;for(int i=0;i<ll.size();i++)for(auto t:a[ll[i]])if(t>=0&&!d1[t]){d1[t]=1;ll.push_back(t);}return d1;};
 auto r=reach(adj),rr=reach(rev);vector<int> ids(states,-1),rows;for(int i=0;i<states;i++)if(r[i]&&rr[i]){ids[i]=rows.size();rows.push_back(i);}
 vector<array<int,3>> links;for(auto i:rows){auto a=rev[i];for(int&v:a)v=v<0?-1:ids[v];links.push_back(a);} int siz=rows.size(),inf=10000000;for(auto &ar:links)for(int&v:ar)if(v<0)v=siz;
 printf("all %d SCC %d\n",states,siz);fflush(stdout);
 vector<int> a(siz+1,inf),b1=a;a[ids[z]]=0;mt19937 rng(93);
 for(int j=0;j<n;j++){int e=(rng()&1)*2;for(int i=0;i<siz;i++){auto ar=links[i];b1[i]=min(a[ar[e]],1+min(a[ar[1]],a[ar[2-e]]));}b1.swap(a);
 if((j+1)%1000==0)printf("%d %d\n",j+1,a[ids[z]]);}
}
