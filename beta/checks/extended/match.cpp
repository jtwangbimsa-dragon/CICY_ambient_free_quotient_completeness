// Test all equal-Euler pairs of representatives. There is no injectivity constraint on the target rows.
// First match each row by its c2 pairing, cube and nonvanishing of its square.
// Each new row is tested against the assigned ones for the remaining mixed products.
#include <array>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <unordered_map>
#include <map>
#include <algorithm>
#include <cstdint>
#include <cassert>
using namespace std;
using U=uint64_t;
const int M=15;
struct Mat {
 int id,r,E,c[M];
 int16_t T[M][M][M]={}; int tag[M];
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
     assert(c[i]>=0 && c[i]<=64);
   }
 }
};
using Vec=array<int,M>;
long long dot(const Vec &a,const Vec &b,int r){
    long long t=0;
    for(int s=0;s<r;s++) t+=(long long)a[s]*b[s];
    return t;
}
struct Src{
 Mat a;
 int g,m,r;
 vector<Vec> v,pairing;
 unordered_map<int,vector<int>> pool;
 vector<int> sq, tag;
 vector<char> good;
 int hits=0; long long seen=0, tested=0, nodes=0;
 int ij(int i,int j)const{return i*m+j;}
 Src(string txt, int id,int gg,int n,istream &in):a(txt,id),g(gg),m(n),r(a.r),v(m),pairing(m*m),sq(m*m),tag(m),good(m*m){
  vector<array<Vec,M>> prod(m);
  for(int i=0;i<m;i++){
    in>>tag[i];pool[tag[i]].push_back(i);
    for(int k=0;k<r;k++){in>>v[i][k];assert(abs(v[i][k])<100);}
    assert(in);
    for(int j=0;j<r;j++)for(int k=0;k<r;k++){
      long long val=0;
      for(int h=0;h<r;h++) val+=(long long)a.T[j][k][h]*v[i][h];
      assert(0<=val && val<10000000);
      prod[i][j][k]=val;
    }
  }
  for(int i=0;i<m;i++)for(int j=0;j<=i;j++){
    Vec ab={};bool pos=true;
    for(int k=0;k<r;k++){
      long long x=dot(prod[i][k],v[j],r);assert(abs(x)<1000000000);
      ab[k]=x;pos&=x>=0;
    }
    if(!pos) continue;
    long long u=dot(ab,v[i],r),w=dot(ab,v[j],r);
    // These must equal entries of the target tensor, bounded when read.
    if(u<0||w<0||u>32767||w>32767)continue;
    int l=ij(i,j), h=ij(j,i);
    pairing[l]=pairing[h]=ab;
    sq[l]=u;sq[h]=w;good[l]=good[h]=1;
  }
 }
 struct State{array<vector<int>,M> dom;};
 int val[M],order[M];
 bool visit(const Mat &q,const State &s,int depth){
  nodes++;
  if(depth==q.r)return true;
  int t=-1;
  for(int i=0;i<q.r;i++)if(val[i]<0 && (t<0 || s.dom[i].size()<s.dom[t].size()))t=i;
  order[depth]=t;
  for(int x:s.dom[t]){
   val[t]=x; State u; bool ok=true;
   for(int j=0;j<q.r&&ok;j++)if(val[j]<0){
    for(int y:s.dom[j]){

     int l=ij(x,y);
     if(!good[l]||sq[l]!=q.T[t][t][j]||sq[ij(y,x)]!=q.T[t][j][j])continue;
     int k=0;
     for(;k<depth;k++){
       int p=order[k];
       if(dot(pairing[l],v[val[p]],r)!=q.T[t][j][p])break;
     }
     if(k==depth)u.dom[j].push_back(y);
    }
    ok=!u.dom[j].empty();
   }
   if(ok&&visit(q,u,depth+1))return true;
   val[t]=-1;
  }
  return false;
 }
 void run(const Mat &q){
  for(int i=0;i<q.r;i++)if(q.c[i]%g)return;
  seen++;

  for(int i=0;i<q.r;i++)if(!pool.count(q.tag[i]))return;
  State s;
  for(int i=0;i<q.r;i++){
    s.dom[i]=pool.at(q.tag[i]);val[i]=-1;
  }
  tested++;
  if(visit(q,s,0)){
    hits++;cout<<a.id<<" "<<q.id;
    for(int i=0;i<q.r;i++)cout<<" "<<val[i];
    cout<<"\n";
  }
 }
};
int main(){
 ios::sync_with_stdio(false);
 map<int,vector<pair<int,string>>> byE;
 ifstream file("test_shapes.tmp");string s; int k=0;
 while(getline(file,s))byE[stoi(s)].push_back({++k,s});
 assert(k==6893 && file.eof());
 ifstream in("sources.tmp");
 vector<Mat> targets;int E=1234;int id,g,m;
 while(in>>id>>g>>m){
   getline(in,s);getline(in,s);Src x(s,id,g,m,in);
   assert(m<3000);if(E!=x.a.E){
     E=x.a.E;targets.clear();targets.reserve(byE[E].size());
     for(auto&[i,z]:byE[E])targets.emplace_back(z,i);
   }
   for(auto &q:targets)x.run(q);
   assert(x.hits>0);
 }
 assert(in.eof());
}
