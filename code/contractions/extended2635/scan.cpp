// Exhaust labelled single-row deletions using only line-bundle Euler indices.
// C++17; no table of contraction types, degeneracies, or prior steps is read.
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>
#include <iostream>
#include <fstream>
#include <string>
#include <map>
#include <sstream>
#include <memory>
#include <stdexcept>
using namespace std;
using I=int64_t;
constexpr int R=18,K=24;
using V=array<int,R>;
I choose[48][48]={};
uint64_t evaluations=0, leaves=0, checked=0, accepted=0, nonstandard=0;
struct Matrix {
    int m,k;
    V n={};
    array<V,K> c={};
    unsigned mask[R]={};
    Matrix(const string &x) {
        m=x.find('.'); if(m==-1)m=(int)x.size();
        k=(int)(x.size()+1)/(m+1);
        assert(m>0 && m<=R && k>=1 && k<=K && int(x.size())+1==k*(m+1));
        int sum=0;
        for(int j=0;j<k;j++){
            int total=0;
            for(int i=0;i<m;i++){
                int a=x[j*(m+1)+i]-'0';assert(0<=a && a<=9);
                c[j][i]=a;n[i]+=a;total+=a;
                if(a)mask[i]|=1u<<j;
            }
            assert(total>=2);
        }
        for(int i=0;i<m;i++){n[i]--;assert(n[i]>0 && n[i]<20);sum+=n[i];}
        assert(sum==k+3);
    }
    // In a row where L=0 any partial selection contributes zero. The only
    // choices are none and all, so all incident columns have one common bit.
    I chi(V L) const {
        evaluations++;
        unsigned blocks[K]; int b=k;
        for(int j=0;j<b;j++)blocks[j]=1u<<j;
        int S[R],s=0;
        unsigned odd=0;
        for(int i=0;i<m;i++)if(L[i]==0){
            unsigned group=mask[i];int w=0;
            if(n[i]%2)odd^=(group&-group);
            for(int a=0;a<b;a++){
                if(group&blocks[a])group|=blocks[a];
                else blocks[w++]=blocks[a];
            }
            blocks[w++]=group;b=w;
        }else{assert(0<L[i] && n[i]+L[i]<48);S[s++]=i;}
        V add[K]={};int sign[K],count=0;
        for(int a=0;a<b;a++){
            unsigned bits=blocks[a];
            for(unsigned y=bits;y;y&=y-1){
                int j=__builtin_ctz(y);
                for(int l=0;l<s;l++)add[count][l]+=c[j][S[l]];
            }
            bool allow=true,has=false;
            for(int l=0;l<s;l++){
                if(add[count][l]>L[S[l]])allow=false;
                if(add[count][l])has=true;
            }
            // Selected subset sign, and (-1)^n for saturated zero rows
            int z=(__builtin_popcount(bits)+__builtin_popcount(bits&odd))%2 ? -1 : 1;
            if(!allow){add[count].fill(0);continue;}
            if(!has && z==-1)return 0;
            sign[count++]=z;
        }
        auto go=[&](auto&& self,int a)->I {
            if(a==count){
                I v=1;leaves++;
                for(int h=0;h<s;h++){int i=S[h];v*=choose[n[i]+L[i]][n[i]];}
                return v;
            }
            I ret=self(self,a+1);
            for(int h=0;h<s;h++)if(add[a][h]>L[S[h]])return ret;
            for(int h=0;h<s;h++)L[S[h]]-=add[a][h];
            ret+=sign[a]*self(self,a+1);
            for(int h=0;h<s;h++)L[S[h]]+=add[a][h];
            return ret;
        };
        return go(go,0);
    }
    I euler() const{
        I z=0;assert(chi(V{})==0);
        for(int i=0;i<m;i++){V e={};e[i]++;z+=(n[i]+1)*chi(e);}
        for(int j=0;j<k;j++)z-=chi(c[j]);
        return 2*z;
    }
    string drop(int r)const{
        string joined(m-1,'0');
        vector<string> cols;
        for(int j=0;j<k;j++){
            if(c[j][r]>1)return "";
            string a;
            for(int i=0;i<m;i++)if(r!=i)a+=char('0'+c[j][i]);
            if(c[j][r]){
                assert(a.find_first_not_of('0')!=string::npos);
                for(int i=0;i<m-1;i++){joined[i]+=a[i]-'0';assert(joined[i]<='9');}
            }else cols.push_back(a);
        }
        cols.push_back(joined);
        sort(cols.begin(),cols.end());
        string z;
        for(auto &a:cols){if(z.size())z.push_back('.');z+=a;}
        return z;
    }
};
struct Data{
    int id;I eta;
    vector<I> cubic,c2;
};
map<string,Data> known;
ofstream states("results/numbers.tsv"),edges("results/arrows.tsv");
int trace(const string& key,const Matrix &M,I eta){
    auto ins=known.emplace(key,Data{(int)known.size(),eta,{},{}});
    auto &D=ins.first->second;assert(eta==D.eta);
    if(!ins.second)return D.id;
    int m=M.m;
    V L={};I singles[R],pairs[R][R];
    for(int i=0;i<m;i++){L[i]++;singles[i]=M.chi(L);L[i]--;}
    for(int i=0;i<m;i++)for(int j=i;j<m;j++){
        L[i]++;L[j]++;pairs[i][j]=M.chi(L);L[i]--;L[j]--;
    }
    // Finite differences of chi recover the cubic, including repeated factors.
    for(int i=0;i<m;i++)for(int j=i;j<m;j++)for(int k=j;k<m;k++){
        L[i]++;L[j]++;L[k]++;
        I v=M.chi(L)-pairs[i][j]-pairs[i][k]-pairs[j][k]+singles[i]+singles[j]+singles[k];
        L[i]--;L[j]--;L[k]--;
        assert(v>=0);D.cubic.push_back(v);
        if(i==k){assert(v==pairs[i][i]-2*singles[i]);D.c2.push_back(12*singles[i]-2*v);}
    }
    states<<D.id<<'\t'<<key<<'\t'<<eta<<'\t';
    for(auto a:D.c2)states<<a<<' ';
    states<<'\t'; for(auto a:D.cubic)states<<a<<' ';states<<'\n';
    for(int r=0;r<m;r++){
        string after=M.drop(r);
        if(after.empty()){nonstandard++;continue;}
        checked++;Matrix A(after);
        I t=A.euler();
        V merged={};
        for(int j=0;j<M.k;j++)if(M.c[j][r])
            for(int h=0;h<M.m;h++)if(h!=r)merged[h-(h>r)]+=M.c[j][h];
        V twice=merged;for(auto &x:twice)x*=2;
        I cube=A.chi(twice)-2*A.chi(merged);assert(cube>=0);
        int id=-1;
        if(t==eta){
            id=trace(after,A,t); accepted++;
            auto &d=known.at(after);
            int v=0,w=0;
            for(int i=0;i<m;i++){
                if(i!=r)assert(D.c2[i]==d.c2[i-(i>r)]);
                for(int j=i;j<m;j++)for(int k=j;k<m;k++,v++)
                    if(i!=r && j!=r && k!=r)assert(D.cubic[v]==d.cubic[w++]);
            }
            assert(w==(int)d.cubic.size());
        }
        edges<<D.id<<'\t'<<r<<'\t'<<id<<'\t'<<t<<'\t'<<cube<<'\n';
    }
    return D.id;
}
int main(){
    for(int i=0;i<48;i++){choose[i][0]=1;for(int j=1;j<=i;j++)choose[i][j]=choose[i-1][j]+choose[i-1][j-1];}
    ifstream input("results/roots.txt");int num,nr=0;string name,key;
    ofstream roots("results/index.tsv");
    assert(states && edges && roots && input);
    while(input>>num>>name>>key){
        Matrix M(key);
        auto id=trace(key,M,M.euler());nr++;
        roots<<num<<'\t'<<name<<'\t'<<id<<'\n';
        if(nr%500==0)cerr<<nr<<" roots, "<<known.size()<<" vertices, "<<checked<<" tested rows\n";
    }
    assert(input.eof() && nr>0);
    states.flush();edges.flush();roots.flush();assert(states && edges && roots);
    cout<<"union: roots "<<nr<<" matrices "<<known.size()<<" nonstandard "<<nonstandard<<" standard "<<checked<<" equal Euler "<<accepted<<" line indices "<<evaluations<<" nonzero subset evaluations "<<leaves<<"\n";
}
