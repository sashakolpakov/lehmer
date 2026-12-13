#include <complex>
#include <vector>
#include <array>
#include <unordered_map>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <algorithm>
using namespace std;
using C=complex<double>; using Vec=array<short,10>; struct Hash{size_t operator()(Vec const&k)const{size_t h=1290129;for(auto a:k) h=h*1000003+(int)a;return h;}};
int main(int argc,char**argv){int d=atoi(argv[1]),n=atoi(argv[3]),cap=argc>4?atoi(argv[4]):3000000;double R=atof(argv[2]);vector<int>p;
if(argc>5){for(auto a=argv[5];*a;++a)p.push_back(*a-'1');}else if(d==10)p={1,1,0,-1,-1,-1,-1,-1,0,1,1};else if(d==8)p={1,0,0,-1,-1,-1,0,0,1};else if(d==6)p={1,0,-1,-1,-1,0,1};else return 1;
vector<C>roots(d);for(int i=0;i<d;i++)roots[i]=1.2*exp(C(0,0.43+i*2*M_PI/d));for(int j=0;j<220;j++)for(int i=0;i<d;i++){C z=roots[i],den=1.,num=1.;for(int k=d-1;k>=0;k--)num=num*z+(double)p[k];for(int k=0;k<d;k++)if(k!=i)den*=z-roots[k];roots[i]-=num/den;}
sort(roots.begin(),roots.end(),[](auto a,auto b){return abs(a)>abs(b);});vector<vector<C>> cc;vector<double> limits;
for(auto x:roots)if(abs(imag(x))<1e-6||imag(x)>0){cc.emplace_back(d);C pw=1.;for(auto &q:cc.back()){q=pw;pw*=x;}double r=abs(x);limits.push_back(abs(r-1)<1e-7 ? R*R : min(R*R,1/((r-1)*(r-1))));}
unordered_map<Vec,int,Hash> index;vector<Vec>vs;vector<array<int,3>> links;Vec v{};index[v]=0;vs.push_back(v);links.push_back({-1,-1,-1});
for(unsigned i=0;i<vs.size();i++){v=vs[i];Vec z{};for(int j=d-1;j>=1;j--)z[j]=v[j-1]-p[j]*v[d-1];z[0]=-p[0]*v[d-1];for(int digit=-1;digit<=1;digit++){Vec y=z;y[0]+=digit;int t;
auto it=index.find(y);if(it!=index.end())t=it->second;else{bool ok=1;for(int r=0;r<cc.size()&&ok;r++){C e=0.;for(int j=0;j<d;j++)e+=(double)y[j]*cc[r][j];ok=norm(e)<limits[r]-1e-7;}if(!ok)continue;t=vs.size();if(t>cap){printf("cap\n");return 2;}index.emplace(y,t);vs.push_back(y);links.push_back({-1,-1,-1});}links[t][digit+1]=i;}}
int S=vs.size();printf("forward states %d\n",S);fflush(stdout);vector<int> ids(S,-1),rows{0};ids[0]=0;for(int i=0;i<rows.size();i++)for(auto target:links[rows[i]])if(target>=0&&ids[target]<0){ids[target]=rows.size();rows.push_back(target);}int sz=rows.size();vector<array<int,3>>tab;for(auto j:rows){auto a=links[j];for(int&v:a)v=v>=0&&ids[v]>=0?ids[v]:sz;tab.push_back(a);}printf("SCC %d\n",sz);fflush(stdout);int inf=10000000;vector<int>a(sz+1,inf),b=a;a[0]=0;mt19937 rng(93);for(int j=0;j<n;j++){int e=(rng()&1)*2;for(int i=0;i<sz;i++){auto v=tab[i];b[i]=min(a[v[e]],1+min(a[v[1]],a[v[2-e]]));}b.swap(a);if((j+1)%1000==0)printf("%d %d\n",j+1,a[0]);}}
