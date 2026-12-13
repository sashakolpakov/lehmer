#include <cstdio>
#include <algorithm>
#include <vector>
using namespace std;
using U=unsigned long long;
int main(){
  for(int n=4;n<=6;n++){
    int N=1<<n,card[64]{},edgeID[6][6]{},edges[64]{},starting[6]{},cap[64][6]{},e=0;
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
      edgeID[i][j]=1<<e++; starting[i]|=edgeID[i][j];
    }
    for(int M=1;M<N;M++){
      card[M]=__builtin_popcount(unsigned(M));int prv=-1;
      for(int i=0;i<n;i++) if(M&(1<<i)){if(prv>=0)edges[M]|=edgeID[prv][i];prv=i;}
      for(int g=0;g<n;g++)for(int b=0;b<n;b++){
        int mm=M&(((1<<(g+1))-1)<<b);cap[M][g]=max(cap[M][g],__builtin_popcount(unsigned(mm)));
      }
    }
    vector<int> B(1<<e),D(1<<e);
    for(int A=1;A<1<<e;A++)for(int i=0;i<n;i++){
      B[A]=max(B[A],__builtin_popcount(unsigned(A&starting[i])));
      for(int j=i+1;j<n;j++) if(A&edgeID[i][j])D[A]=max(D[A],j-i);
    }
    for(int q=2;q<=9;q++){
      int nlists=1;for(int i=0;i<n;i++)nlists*=q-1;
      U fixed=0, all=0, multi=0, multiplek=0, sh=0, tightmulti=0, nonemptyB=0;
      for(int sheet=0;sheet<nlists;sheet++){
        int t=sheet,v[6]{},sums[64]{};bool nz[64]{true},prim[64]{};
        for(int i=0;i<n;i++){v[i]=1+t%(q-1);t/=q-1;}
        for(int M=1;M<N;M++){
          int i=__builtin_ctz(unsigned(M));sums[M]=(sums[M&(M-1)]+v[i])%q;bool proper=true;
          for(int K=M;K;K&=K-1)if(!nz[M^(K&-K)]){proper=false;break;}
          prim[M]=proper&&!sums[M];nz[M]=proper&&sums[M];
        }
        for(int s=2;s<=n;s++){
          int rel[64]{},parts[64][7]{};parts[0][0]=1;
          for(int M=1;M<N;M++){
            rel[M]=(prim[M]&&card[M]<=s)?edges[M]:0;
            for(int K=M;K;K&=K-1)rel[M]|=rel[M^(K&-K)];
            for(int I=M;I;I=(I-1)&M)if((I&(M&-M))&&prim[I]&&card[I]<=s)
              for(int k=1;k<=card[M];k++)parts[M][k]+=parts[M^I][k-1];
            if(!rel[M])continue;
            nonemptyB++;
            int b=B[rel[M]], delta=D[rel[M]], qr=cap[M][delta]-1;
            if(b>qr){printf("B>Q-1 n=%d q=%d M=%d s=%d sheet=%d\n",n,q,M,s,sheet);return 2;}
            int tot=0,nk=0;
            for(int k=1;k<=card[M];k++)if(parts[M][k]){
              fixed++;tot+=parts[M][k];nk++;if(parts[M][k]>1)multi++;
              int bound=1;for(int j=0;j<card[M]-k;j++)bound*=max(1,b);
              if(parts[M][k]>bound){printf("fixed fail\n");return 3;}
              if(parts[M][k]>1 && parts[M][k]==bound)tightmulti++;
            }
            if(tot){
              all++;if(nk>1)multiplek++;if(b<qr)sh++;
              int bound=1;for(int j=0;j<card[M]-(card[M]+s-1)/s;j++)bound*=max(1,b);
              if(tot>bound){printf("summed fail\n");return 4;}
            }
          }
        }
      }
      printf("%d %d %d %llu %llu %llu %llu %llu %llu %llu\n",n,q,nlists,fixed,all,multi,multiplek,sh,tightmulti,nonemptyB);
    }
  }
}
