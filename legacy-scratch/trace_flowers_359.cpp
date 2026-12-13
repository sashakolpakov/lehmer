#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using U=uint64_t;
using Entry=std::pair<U,U>;
std::vector<Entry> v;
std::array<U,63> a;
std::vector<U> stackv;
int n,h,r;
void enumerate(int start,int left,U sum,U mask) {
 if(!left){v.emplace_back(sum,mask);return;}
 for(int i=start;i<=n-left;++i) enumerate(i+1,left-1,sum+a[i],mask|(U(1)<<i));
}
bool pack(size_t start,size_t end,U occupied){
 if(int(stackv.size())==r) return true;
 for(size_t i=start;i+size_t(r-stackv.size())<=end;++i) if(!(occupied&v[i].second)){
  stackv.push_back(v[i].second);
  if(pack(i+1,end,occupied|v[i].second))return true;
  stackv.pop_back();
 }
 return false;
}
int main(int argc,char**argv){
 n=std::stoi(argv[1]);h=std::stoi(argv[2]);r=std::stoi(argv[3]);
 using Row=std::array<long long,5>;
 // y^5+y^4-5y^3-5y^2+4y+3=0 for y=beta+1/beta
 Row back={2,0,0,0,0},curr={0,1,0,0,0},f={3,4,-5,-5,1};
 std::array<U,5> w={1,1234567891011ULL,1514854121207ULL,172257765528531ULL,976726676586657ULL};
 for(int i=0;i<n;++i){Row next={};for(int d=0;d<5;++d){
  a[i]+=w[d]*U(curr[d]);
  next[d]=(d?curr[d-1]:0)-curr[4]*f[d]-back[d];}
  back=curr;curr=next;
 }
 enumerate(0,h,0,0);std::sort(v.begin(),v.end());
 for(size_t i=0;i<v.size();){size_t e=i+1;while(e<v.size()&&v[e].first==v[i].first)++e;
 if(e-i>=size_t(r)&&pack(i,e,0)){
 for(U mask:stackv){for(int t=0;t<n;++t)if((mask>>t)&1U)std::cout<<1+t<<" ";std::cout<<"\n";}return 0;}
 i=e;}
 std::cout<<"no packing at tested parameters\n";
}
