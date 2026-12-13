#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using U=std::uint64_t;
int b,clear,pos,split,suffix;
double ga,bound;
U weights[65]; std::unordered_map<U,U> tab;
void lo(int j,double real,U hash,U word,int used) {
 if (j==split) {tab.emplace(hash,word);return;}
 for(int a=-b;a<=b;++a){
  if(j==0 && std::abs(a)!=1)continue; if(j==1 && std::abs(a)!=b)continue; if(j==2 && a!=0)continue; if(used && std::abs(a)==b)continue;
  auto x=real*ga+a;if(std::abs(x)>bound)continue;
  lo(j+1,x,hash+weights[j]*a,word*(2*b+1)+(a+b),used+(std::abs(a)==b));
 }
}
bool hi(int j,double real,U hash,U word) {
 if(j<split){auto it=tab.find(-hash);if(it==tab.end())return false;
  std::vector<int> coeff(pos+1);U w=it->second;
  for(int i=split-1;i>=0;i--){coeff[i]=w%(2*b+1)-b;w/=2*b+1;}
  for(int i=split;i<=pos;i++){coeff[i]=word%(2*b+1)-b;word/=2*b+1;}
  std::cout<<b<<" "<<pos<<" "<<suffix;for(int a:coeff)std::cout<<" "<<a;std::cout<<std::endl;return true;
 }
 int low=-b,high=b;
 if(j==pos)low=high=-1;
 else if(j>pos-suffix)low=high=b-1;
 else if(j==pos-suffix)low=high=b;
 else if(j==pos-suffix-1)low=high=0; else {low=1-b;high=b-1;}
 for(int a=low;a<=high;++a) {
  auto x=real*ga+a;if(std::abs(x)>bound)continue;
  if(hi(j-1,x,hash+weights[j]*a,word*(2*b+1)+(a+b)))return true;
 }
 return false;
}
int main(){
 for(int B:{2,3}){
 b=B;clear=(b==2)?2:6;ga=std::pow(1.1762808182599175,b==2?5:7);bound=b/(ga-1)+1.e-8;
 std::array<int,11> poly=b==2?std::array<int,11>{1,-4,5,-1,-6,9,-6,-1,5,-4,1}:std::array<int,11>{1,-6,14,-22,27,-29,27,-22,14,-6,1};
 U seed=12345678901234567ULL;for(int i=0;i<10;i++) {seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;weights[i]=seed;}
 for(int i=10;i<65;i++){weights[i]=0;for(int k=0;k<10;k++)weights[i]-=weights[i-10+k]*poly[k];}
 bool found=false;
 for(pos=10;pos<=39 && !found;pos++){
  int nsplit=(pos-2)/2;if(nsplit!=split||tab.empty()){split=nsplit;tab.clear();lo(0,0,0,0,0);}
  if(tab.size()>2500000)break;
  for(suffix=1;suffix<=1;suffix++){if(hi(pos,0,0,0)){found=true;break;}}
 }
 if(!found)std::cout<<"none "<<b<<std::endl;
 tab.clear();
 }
}
