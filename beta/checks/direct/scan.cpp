// All 95443 possible reduced matrices against direct saturated nonnegative-cone embeddings. One Euler slice at a time.
#include <array>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <unordered_map>
#include <set>
#include <map>
#include <tuple>
#include <algorithm>
#include <cstdint>
#include <cassert>
using namespace std;
using U=uint64_t;
using B=__uint128_t;
const int M=15;
int pop(B x){return __builtin_popcountll((U)x)+__builtin_popcountll((U)(x>>64));}
int tz(B x){return (U)x?__builtin_ctzll((U)x):64+__builtin_ctzll((U)(x>>64));}
struct Mat {
 int id,r,E,c[M];
 int16_t T[M][M][M]={}; int tag[M]; bool eq[M][M];
 Mat(string s,int id_):id(id_){
   istringstream in(s);string d,q;in>>E;
   vector<int> cs;int x;while(in>>x)cs.push_back(x);
   in.clear();in>>q;assert(q=="|");in>>d;r=d.size();assert(r<=M && cs.size()==r);
   U key=0;
   for(int i=0;i<r;i++){key|=U(d[i]-48)<<(4*i);c[i]=cs[i];}
   vector<vector<int>> C;
   while(in>>q){vector<int> u; for(int i=0;i<r;i++)for(int k=0;k<q[i]-48;k++)u.push_back(i);C.push_back(u);}
   sort(C.begin(),C.end(),[](auto&a,auto&b){return a.size()<b.size();});
   unordered_map<U,long long> p{{key,1}},w;
   for(auto &col:C){
     w.clear();
     for(auto [k,val]:p)for(int i:col)if((k>>(4*i))&15)w[k-(U(1)<<(4*i))]+=val;
     p.swap(w);
   }
   for(auto [k,val]:p){
     int a[3]={},h=0;
     for(int i=0;i<r;i++)for(int l=(k>>(4*i))&15;l;l--)a[h++]=i;
     assert(h==3 && val<=32767);
     do{T[a[0]][a[1]][a[2]]=val;}while(next_permutation(a,a+3));
   }
   for(int i=0;i<r;i++) {
     bool sq=false;for(int j=0;j<r;j++)sq|=T[i][i][j]>0;
     tag[i]=((T[i][i][i]*2+sq)*100+c[i]);
     assert(c[i]>=24 && c[i]<=64);
     for(int j=0;j<r;j++){
       eq[i][j]=true;
       for(int k=0;k<r&&eq[i][j];k++)for(int z=0;z<r;z++)if(T[i][k][z]!=T[j][k][z]){eq[i][j]=false;break;}
     }
   }

 }
};
struct Source{
 Mat &A;
 int m=0,ix[128][2], l[128], support[128], tag[128];
 int n; unsigned int all;
 vector<int16_t> tr;
 unordered_map<int,B> pool;
 vector<unordered_map<int,B>> partner;
 int tri(int i,int j,int k){return tr[(i*m+j)*m+k];}
 Source(Mat &a):A(a){
  n=A.r;all=(1u<<n)-1;
  // At most two summands by the c2 bounds. Check the storage limit before writing.
  for(int i=0;i<n;i++){
   assert(m<128);ix[m][0]=i;l[m]=1;support[m]=1<<i;m++;
  }
  for(int i=0;i<n;i++)for(int j=i;j<n;j++)if(A.c[i]+A.c[j]<=64){
   assert(m<128);ix[m][0]=i;ix[m][1]=j;l[m]=2;support[m]=(1<<i)|(1<<j);m++;
  }
  assert(m<=128);
  tr.resize(m*m*m);
  for(int i=0;i<m;i++)for(int j=0;j<m;j++)for(int k=0;k<m;k++){
   int z=0;
   for(int h=0;h<l[i];h++)for(int u=0;u<l[j];u++)for(int v=0;v<l[k];v++)
    z+=A.T[ix[i][h]][ix[j][u]][ix[k][v]];
   assert(z<=32767);
   tr[(i*m+j)*m+k]=z;
  }
  partner.resize(m);
  for(int a=0;a<m;a++){
   bool sq=false;for(int j=0;j<n;j++)sq|=tri(a,a,j)>0;
   int price=A.c[ix[a][0]]+(l[a]==2?A.c[ix[a][1]]:0);
   tag[a]=(tri(a,a,a)*2+sq)*100+price;
   pool[tag[a]]|=B(1)<<a;
   for(int b=0;b<m;b++)partner[a][(tri(a,a,b)<<16)|tri(a,b,b)] |= B(1)<<b;
  }
 }
 int value[M],order[M];
 bool visit(Mat &Q,B*options,int level,unsigned cover){
   if(level==Q.r)return cover==all;
   int first=-1,cost=150;
   for(int i=0;i<Q.r;i++)if(options[i]){
     int w=pop(options[i]);if(w<cost){cost=w;first=i;}
   }
   assert(first>=0);
   int i=first;order[level]=i;
   for(B pos=options[i];pos;pos&=pos-1){
     int a=tz(pos);value[i]=a;
     unsigned cc=cover|support[a]; if(__builtin_popcount(all^cc)>2*(Q.r-level-1))continue;
     B next[M]={};bool ok=true;
     for(int j=0;j<Q.r;j++)if(j!=i&&options[j]){
        auto pairIt=partner[a].find((Q.T[i][i][j]<<16)|Q.T[i][j][j]);
        if(pairIt==partner[a].end()){ok=false;break;}
        B opt=options[j]&pairIt->second;
        if(!Q.eq[i][j])opt&=~(B(1)<<a);
        for(int h=0;h<level&&opt;h++){
          int k=order[h],b=value[k],expect=Q.T[i][k][j];
          for(B r=opt;r;r&=r-1){
            int z=tz(r);
            if(tri(a,b,z)!=expect)opt&=~(B(1)<<z);
          }
        }
        if(!opt){ok=false;break;}
        next[j]=opt;
     }
     if(ok&&visit(Q,next,level+1,cc))return true;
   }
   return false;
 }
 bool match(Mat &Q){
   if(2*Q.r<n)return false;
   B opt[M]={};
   unsigned touch=0;
   for(int i=0;i<Q.r;i++){
      auto it=pool.find(Q.tag[i]);if(it==pool.end())return false;
      opt[i]=it->second;
      for(B x=opt[i];x;x&=x-1)touch|=support[tz(x)];
   }
   if(touch!=all || !visit(Q,opt,0,0)) return false;
   return true;
 }
};
int main() {
 ios::sync_with_stdio(false);
 string s;
 map<int,vector<pair<int,string>>> starts,targets;
 int lineno=0;
 ifstream f0("src_shape.tmp");while(getline(f0,s))starts[stoi(s)].push_back({++lineno,s});
 lineno=0;
 ifstream f1("all_shape.tmp");while(getline(f1,s)){
   lineno++;if(starts.count(stoi(s)))targets[stoi(s)].push_back({lineno,s});
 }
 long long tested=0,hits=0;
 for(auto&[e,list]:starts){
    // Bound resident tensors by processing targets in chunks.
    for(int base=0;base<targets[e].size();base+=1024){
      vector<Mat> batch;batch.reserve(1024);
      for(int t=base;t<base+1024&&t<targets[e].size();t++)
        batch.emplace_back(targets[e][t].second,targets[e][t].first);
      for(auto&[num,config]:list){
         Mat A(config,num);Source pool(A);
         for(auto&Q:batch){
           tested++;
           if(!pool.match(Q))continue;
           hits++;
           cout<<num<<" "<<Q.id;
           for(int i=0;i<Q.r;i++){
             int a=pool.value[i];cout<<' '<<pool.ix[a][0]+1;
             if(pool.l[a]==2)cout<<'+'<<pool.ix[a][1]+1;
           }
           cout<<"\n";
         }
      }
    }
    if (e==starts.rbegin()->first) cerr<<"Equal-Euler pairs "<<tested<<", numerical matches "<<hits<<"\n";
 }
 assert(tested==13358105 && hits==23608);
}
