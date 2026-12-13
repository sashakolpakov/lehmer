#define main oldmain
#include "lehmer-period-returns.cpp"
#undef main
struct Branch{
 vector<Node> list;vector<unordered_map<V,int,Hash>> seen; vector<double> bound; vector<int> gap;
 int step,at=0;
 Branch(int dir):seen(k),bound(k),gap(k),step(dir){
  V one{};one[0]=1;
  for(int j=0;j<k;j++){
   int jj=(j+step+k)%k;
   gap[j]=(step*(pos[jj]-pos[j])+q)%q;double B=0;
   for(int i:pos){int dst=(step*(i-pos[j])+q)%q;if(!dst)dst=q;B+=1/w[dst];}
   bound[j]=B/(1-1/w[q]);
   if(bound[j]+1e-8>=1){seen[j][one]=list.size();list.push_back({one,j,-1,1});}
  }
 }
 vector<pair<int,int>> path(int nd,int offset,int sign)const{
  vector<pair<int,int>> out;
  while(nd>=0){auto& n=list[nd]; if(n.sgn)out.push_back({offset,sign*n.sgn});nd=n.parent;if(nd>=0)offset-=step*gap[list[nd].phase];}
  return out;
 }
};
V inv_basis[10];
V inverse(V a){V s{};for(int i=0;i<10;i++)for(int j=0;j<10;j++)s[i]+=a[j]*inv_basis[j][i];return s;}
void show(vector<pair<int,int>> v,int phase,int nodes){
 sort(v.begin(),v.end());int lo=v[0].first;printf("RET q=%d P=",q);for(int x:pos)printf("%d,",x);
 printf(" phase=%d deg=%d nodes=%d coeff=", (((pos[phase]+lo)%q)+q)%q,v.back().first-lo,nodes);
 for(auto [i,e]:v)printf("%d:%d,",i-lo,e);puts("");fflush(stdout);
}
int dofind(){
 Branch f(-1),r(1); int count=0;
 while(f.at<(int)f.list.size()&&r.at<(int)r.list.size()&&count<LIM){
  auto& b=(count%2==0)?f:r; auto& other=(count%2==0)?r:f;
  int at=b.at++;Node cur=b.list[at]; int j=(cur.phase+b.step+k)%k;int g=b.gap[cur.phase];V a=mul(cur.v,g);double real=0;for(int i=0;i<10;i++)real+=a[i]*w[i];count++;
  V m=inverse(a);
  for(int s:{-1,1}){
   V v=m;for(int&i:v)i*=s;
   auto it=other.seen[j].find(v);
   if(it!=other.seen[j].end()){
    auto word=b.path(at,0,1),rest=other.path(it->second,b.step*g,-s);
    word.insert(word.end(),rest.begin(),rest.end());show(word,cur.phase,count);return 1;
   }
  }
  for(int e:{-1,0,1}){
   if(abs(real+e)>b.bound[j]+1e-8)continue; V u=a;u[0]+=e;
   if(u==V{}){auto word=b.path(at,0,1);if(e)word.push_back({b.step*g,e});show(word,cur.phase,count);return 1;}
   if(b.seen[j].emplace(u,b.list.size()).second)b.list.push_back({u,j,at,e});
  }
 }
 bool cert=f.at==(int)f.list.size()||r.at==(int)r.list.size();
 printf("%s q=%d P=",cert?"CERT":"UNRES",q);for(int x:pos)printf("%d,",x);printf(" nodes=%d\n",count);fflush(stdout);return cert?-1:0;
}
void runall(int i){if(pos.size()==k){if(canonical())dofind();return;}if(i>=q||pos.size()+q-i<k)return;pos.push_back(i);runall(i+1);pos.pop_back();runall(i+1);}
int main(int argc,char**argv){q=atoi(argv[1]);k=atoi(argv[2]);LIM=atoi(argv[3]);for(int j=0;j<=200;j++)w[j]=pow(t,j);
 V v{};v[0]=1;for(int j=0;j<10;j++){inv_basis[j]=v;int h=v[0];for(int i=0;i<9;i++)v[i]=v[i+1]-h*p[i+1];v[9]=-h;}
 if(argc>4){for(int i=4;i<argc;i++)pos.push_back(atoi(argv[i]));dofind();}else{pos.push_back(0);runall(1);}
}
