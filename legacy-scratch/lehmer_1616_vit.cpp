#include <cstdlib>
#include <algorithm>
#include <iostream>
#include <vector>
#include <random>
using namespace std;
int main(int argc,char**argv) {
 int n,z; cin>>n>>z;
 vector<int> A(n),B(n),C(n);
 for (int i=0;i<n;i++) cin>>A[i]>>B[i]>>C[i];
 vector<int> v(n+1),w(n+1); v[n]=w[n]=1000000000;
 mt19937 engine(44853);
 for(auto l:{10000,100000,500000}){
   fill(v.begin(),v.begin()+n,0); for(int h=0;h<l;h++){
    bool s=engine()%2;
    for (int i=0;i<n;i++) w[i]=min(v[s?C[i]:A[i]],1+min(v[B[i]],v[s?A[i]:C[i]]));
    swap(w,v);
   }
   cout<< l << " " << double(v[z])/l<<endl;
 }
}
