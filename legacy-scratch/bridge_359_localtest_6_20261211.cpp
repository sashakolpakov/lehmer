#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
using namespace std;
using U=unsigned long long;
struct Counters { U rows=0, targets=0, competing=0, local=0, partitions=0, multi=0, localMulti=0, tighter=0; void add(const Counters& c){ rows+=c.rows; targets+=c.targets; competing+=c.competing; local+=c.local; partitions+=c.partitions; multi+=c.multi; localMulti+=c.localMulti; tighter+=c.tighter;} };
int main(){
  Counters all; U totalword=0,multiword=0,lowergap=0,twok=0;
  for(int n=6;n<=6;n++) for(int q=2;q<=6;q++){
    int N=1<<n,pc[64]{},lastGap[64]{},hit[64][6]{},cap[64][6]{};
    for(int mask=1;mask<N;mask++){
      pc[mask]=__builtin_popcount(unsigned(mask));
      int prev=-1;
      for(int i=0;i<n;i++) if(mask&(1<<i)){if(prev>=0) lastGap[mask]=max(lastGap[mask],i-prev);prev=i;}
      for(int g=0;g<n;g++) for(int b=0;b<n;b++){
        int val=pc[0]; for(int i=b;i<n&&i<=b+g;i++) if(mask&(1<<i)) val++;
        cap[mask][g]=max(cap[mask][g],val);if(val) hit[mask][g]|=1<<b;
      }
    }
    int nlists=1;for(int i=0;i<n;i++) nlists*=q-1;
    Counters z;
    for(int sheet=0;sheet<nlists;sheet++){
      int t=sheet,v[6]{},sgap[7]{},sums[64]{};
      bool good[64]{},prim[64]{},ever[64]{};
      for(int i=0;i<n;i++){v[i]=1+t%(q-1);t/=q-1;}
      for(int pos=0;pos<N;pos++){
        bool nozero[64]{}; nozero[0]=true;int cur[64]{};
        for(int M=1;M<N;M++){
          int i=__builtin_ctz(unsigned(M));cur[M]=(cur[M&(M-1)]+((pos>>i&1)?q-v[i]:v[i]))%q;
          bool properfree=true;
          for(int K=M;K;K&=K-1) if(!nozero[M^(K&-K)]){properfree=false;break;}
          nozero[M]=properfree&&cur[M];
          if(properfree&&!cur[M]) {sgap[pc[M]]=max(sgap[pc[M]],lastGap[M]);ever[M]=true;}
          if(!pos){good[M]=nozero[M];prim[M]=properfree&&!cur[M];sums[M]=cur[M];}
        }
      }
      z.rows++;
      for(int s=1;s<=n;s++){
        int g=0; for(int j=1;j<=min(n,2*s);j++) g=max(g,sgap[j]);
        int room[9],num[9]{};fill(room,room+q,N-1);
        for(int M=1;M<N;M++)if(good[M]&&pc[M]<=s){int y=sums[M];num[y]++;room[y]&=hit[M][g];}
        for(int y=1;y<q;y++) if(num[y]){
          z.targets++; if(num[y]>1){z.competing++;if(g<n-1)z.local++;}
          if(!room[y]){printf("target fail q=%d n=%d sheet=%d s=%d y=%d g=%d\n",q,n,sheet,s,y,g);return 1;}
        }
        if(s==1) continue; int parts[64][7]{};parts[0][0]=1;
        for(int M=1;M<N;M++){
          int bit=M&-M;
          for(int I=M;I;I=(I-1)&M) if((I&bit)&&prim[I]&&pc[I]<=s){
            for(int k=1;k<=pc[M];k++) parts[M][k]+=parts[M^I][k-1];
          }
          int glocal=0;for(int I=M;I;I=(I-1)&M) if(ever[I]&&pc[I]<=2*(s-1))glocal=max(glocal,lastGap[I]); int localcap=cap[M][glocal]; int ttl=0; for(int j=1;j<=pc[M];j++)ttl+=parts[M][j]; if(ttl){int kinds=0;for(int c=1;c<=pc[M];c++)if(parts[M][c])kinds++;if(kinds>1)twok++;totalword++;if(ttl>1)multiword++;int ub=1;for(int a=0;a<pc[M]-(pc[M]+s-1)/s;a++)ub*=localcap;if(ttl>ub)return 3;} for(int k=1;k<=pc[M];k++) if(parts[M][k]){
            z.partitions++; if(parts[M][k]>1){z.multi++;if(glocal<n-1)z.localMulti++;}
            int b=localcap; if(glocal<g)lowergap++;if(b<glocal+1)z.tighter++;
            int bound=1;for(int a=0;a<pc[M]-k;a++)bound*=b;
            if(parts[M][k]>bound){printf("partition fail q=%d n=%d sheet=%d s=%d M=%d k=%d g=%d cap=%d\n",q,n,sheet,s,M,k,g,b);return 2;}
          }
        }
      }
    }
    all.add(z);printf("%d %d %llu %llu %llu %llu %llu %llu %llu %llu\n",n,q,z.rows,z.targets,z.competing,z.local,z.partitions,z.multi,z.localMulti,z.tighter);
  }
  printf("word_tests_multiple_part_counts=%llu\n",twok);printf("totalwords=%llu multiword=%llu strictlylowergap=%llu\n",totalword,multiword,lowergap);printf("total %llu %llu %llu %llu %llu %llu %llu %llu\n",all.rows,all.targets,all.competing,all.local,all.partitions,all.multi,all.localMulti,all.tighter);
}
