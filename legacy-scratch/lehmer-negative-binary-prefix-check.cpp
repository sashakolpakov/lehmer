#include <array>
#include <iostream>
#include <cstdint>
using namespace std;
constexpr int width=17;
array<int, width> trace{}, digit{}, minimum{};
array<int,11> coeff={1,1,0,-1,-1,-1,-1,-1,0,1,1};
array<uint64_t,width+1> negative{},zero{};
void walk(int n, int form, uint64_t multiplicity){
  if(form < 0) negative[n]+=multiplicity;
  if(form == 0) zero[n]+=multiplicity;
  if(n>0) minimum[n-1]=min(minimum[n-1],form);
  if(n==width) return;
  int linear=0;
  for(int j=0;j<n;++j) linear+=digit[j]*trace[n-j];
  digit[n]=0; walk(n+1,form,multiplicity*2);
  digit[n]=1; walk(n+1,form+10+2*linear,multiplicity);
  digit[n]=-1; walk(n+1,form+10-2*linear,multiplicity);
}
int main(){
 trace[0]=10;
 for(int k=1;k<width;++k){
   int value=k<=10 ? k*coeff[k] : 0;
   for(int j=1;j<=min(10,k-1);++j) value+=coeff[j]*trace[k-j];
   trace[k]=-value;
 }
 walk(0,0,1);
 for(int n=1;n<=width;++n) cout<<n<<" "<<minimum[n-1]<<" "<<negative[n]<<" "<<zero[n]<<"\n";
}
