#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdio>

long long ipow(long long x,int d) {
    long long res=1;
    while(d--) res*=x;
    return res;
}
int main() {
    long long lists=0, positive=0, totals=0;
    int fact[]={1,1,2,6,24,120};
    for(int q=2;q<=9;q++) for(int n:{4,5}) {
        int all=1<<n;
        for(int u=0;u<ipow(q-1,n);u++) {
            ++lists;
            int code=u;
            std::array<int,5> val{};
            for(int j=0;j<n;j++){val[j]=1+code%(q-1);code/=q-1;}
            std::array<int,32> gap{},sum{},sz{};
            std::array<bool,32> primitive{};
            for(int z=1;z<all;z++) {
                int i=std::countr_zero((unsigned)z), rem=z&(z-1);
                sum[z]=(sum[rem]+val[i])%q;
                sz[z]=sz[rem]+1;
                gap[z]=rem?std::max(gap[rem],int(std::countr_zero((unsigned)rem))-i):0;
                if(sum[z]) continue;
                primitive[z]=true;
                for(int w=(z-1)&z;w;w=(w-1)&z)
                    if(!sum[w]) {primitive[z]=false;break;}
            }
            for(int s=2;s<=n;s++) {
                int dp[32][6]={};
                dp[0][0]=1;
                for(int z=1;z<all;z++) {
                    int Delta=0,Q=1,total=0; int succ[5]={};
                    for(int part=z;part;part=(part-1)&z) {
                        if(!primitive[part] || sz[part]>s) continue;
                        Delta=std::max(Delta,gap[part]);
                        for(unsigned u=part;u&(u-1);u&=u-1) {unsigned a=u&(u-1);succ[std::countr_zero(u)]|=(a&-a); }
                        if((part&(z&-z))==0)continue;
                        for(int b=1;b<=sz[z];b++)dp[z][b]+=dp[z^part][b-1];
                    }
                    for(int i=0;i<n;i++)
                        Q=std::max(Q,std::popcount((unsigned)z & (((1u<<(Delta+1))-1)<<i)));
                    int D=1; for(int i=0;i<n;i++)D=std::max(D,std::popcount((unsigned)succ[i]));
                    for(int b=1;b<=sz[z];b++) if(dp[z][b]) {
                        ++positive;
                        assert(D>=1);
                        int choose=fact[sz[z]]/(fact[b]*fact[sz[z]-b]);
                        long long value=dp[z][b];
                        assert(value<=ipow(D,sz[z]-b));
                        assert(ipow(value,D)<=ipow(choose,2*D)*ipow(fact[D],sz[z]-b));
                        total+=value;
                    }
                    if(total) {
                        ++totals;
                        assert(total<=ipow(D,sz[z]-(sz[z]+s-1)/s));
                    }
                }
            }
        }
    }
    std::printf("lists %lld, positive fixed-b checks %lld, positive total checks %lld\n",lists,positive,totals);
}
