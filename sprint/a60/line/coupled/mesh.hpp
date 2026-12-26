#pragma once
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using Z=long long;
template<int N>using V=array<Z,N>;
using tri=V<3>;
using vec=V<10>;
using six=V<6>;
constexpr Z scale=120000;
constexpr Z mul=40;
constexpr Z K=2*9*scale*mul;
constexpr int U[3]={0,0,1}, J[3]={1,2,2}, A[3]={0,1,4};
constexpr int star[2][3]={{2,5,7},{3,6,8}};
Z dot(const vec &a,const vec &b){return inner_product(a.begin(),a.end(),b.begin(),0LL);}

int dist2(int a,int b){
    int d=abs(a-b)%480;
    return min(d,480-d);
}
int F(int t){
    assert(t>=0&&t<=240);
    const int f[]={0,25,100,225,400,625,900,1225,1600,2025,2500,3035,3650,
                   4325,5050,6050,7400,8300,8950,9500,10000,10000};
    int j=t/12;
    return (12-t%12)*f[j]+t%12*f[j+1];
}
struct vertex {
    tri t;
    int mask;
    vector<array<int,6>> values;
};
vector<vertex> grid;
// Intersect all pairs of lines with nonzero determinant, in units of 1/240.
void makegrid(){
    int k=0;
    for(int t=0;t<=240;t++){
        assert(F(t)>=0&&F(t)<=500*t);
        assert(F(t)*480>=1000*t*t);
        if(t>0)assert(F(t)>F(t-1));
    }
    const pair<int,int> normals[]={{1,0},{0,1},{1,-1},{1,1},{2,-1},{1,-2}};
    set<pair<int,int>> points;
    for(auto [a,b]:normals)for(auto [c,d]:normals){
        int D=a*d-b*c;
        if(!D)continue;
        assert(6%D==0);
        for(int s=-960;s<=960;s+=12)for(int t=-960;t<=960;t+=12){
            int x=(s*d-b*t)/D, y=(a*t-c*s)/D;
            if(x<0||x>240||y<0||y>=480||x>min(dist2(0,y),dist2(x,y)))continue;
            points.emplace(x,y);
        }
    }
    for(auto [x,y]:points){
        int loc[]={0,x,y};
        vertex v;
        v.t={x,dist2(0,y),dist2(x,y)};
        bool regular=x<=120&&min(v.t[1],v.t[2])>=120;
        bool irregular=x>=120||min(v.t[1],v.t[2])<=120;
        v.mask=regular+2*irregular;
        assert(v.mask);
        if(regular)k++;
        // Include the entire grid of phases of period one, even non-knot phases.
        for(int z=0;z<240;z++){
            array<int,6> r;
            int u[3];
            for(int i=0;i<3;i++){
                int t=dist2(loc[i],z);
                r[i]=F(t)+F(240-t)-scale;
                u[i]=F(t)-F(240-t);
            }
            for(int e=0;e<3;e++){
                int i=U[e],j=J[e];
                int sign=(Z(u[i])*u[j]>=0?1:-1)*(e==0?1:-1);
                r[3+e]=scale-sign*min(abs(u[i]),abs(u[j]));
                int q=F(v.t[e])-(e?scale:0);
                int diff=10*(q+r[i]+r[j]);
                if(e||regular)assert(diff+r[3+e]<=0);
                if(!e&&irregular)assert(diff-r[3+e]<=0);
            }
            v.values.push_back(r);
        }
        grid.push_back(move(v));
    }
    assert(grid.size()==1693);
    cout<<"Triangle vertices "<<grid.size()<<" regular "<<k<<" all K4 checks passed"<<endl;
}
// star coefficients in mesh order 01,02,12 with shortest 01.
map<six,vector<Z>> cache;
const vector<Z>& one_star(const six &s){
    auto [it,inserted]=cache.try_emplace(s);
    vector<Z> &ans=it->second;
    if(inserted){
        for(const auto &v:grid){
            Z mx=-(1LL<<60);
            for(const auto &r:v.values){
                Z cost=0;
                for(int i=0;i<6;i++)cost+=s[i]*r[i];
                mx=max(mx,cost);
            }
            ans.push_back(mx);
        }
    }
    return ans;
}
using penalties=array<tri,2>;
int edge(int i,int j){assert(i!=j);return i+j-1;}
// Maximum single column correction for each of the 6 bins of shortest edge and status.
six maxima(const vec &w,const penalties &z,const tri &h){
    for(int b=0;b<2;b++)for(int j=0;j<3;j++){
        assert(z[b][j]>=0&&(!z[b][j]||(h[j]&1)));
        assert(z[b][edge(j,(j+1)%3)]+z[b][edge(j,(j+2)%3)]<=mul*w[star[b][j]]);
    }
    six best;
    best.fill(-(1LL<<60));
    for(int i=0;i<3;i++){
        int p[]={U[i],J[i],2-i},r[3];
        for(int a=0;a<3;a++)r[a]=edge(p[U[a]],p[J[a]]);
        six s[2];
        for(int b=0;b<2;b++)for(int a=0;a<3;a++){
            s[b][a]=mul*w[star[b][p[a]]];
            s[b][3+a]=z[b][r[a]];
        }
        const auto &m=one_star(s[0]),&n=one_star(s[1]);
        for(int j=0;j<(int)grid.size();j++){
            auto &v=grid[j];
            Z c=m[j]+n[j];
            for(int a=0;a<3;a++)c+=2*mul*w[A[r[a]]]*(F(v.t[a])-(a?scale:0));
            for(int a=0;a<2;a++)if(v.mask&(1<<a))best[2*i+a]=max(best[2*i+a],c);
        }
    }
    return best;
}
vector<penalties> multipliers(const vec &w,const tri &h){
    set<penalties> terms;
    penalties z{};
    terms.insert(z);
    vector<int> odd;
    for(int e=0;e<3;e++)if(h[e]&1)odd.push_back(e);
    if(odd.size()){
        assert(odd.size()==2);
        int a=odd[0],b=odd[1];
        if(h[a]>h[b])swap(a,b);
        int mid=a+b-1;
        assert(mid>=0&&mid<3);
        assert((mid==U[a]||mid==J[a])&&(mid==U[b]||mid==J[b]));
        for(int m=1;m<=4;m++){
            for(int j=0;j<2;j++)for(int e:odd)
                z[j][e]=m*min(5*w[star[j][mid]],10*w[star[j][2-(a+b-e)]]);
            terms.insert(z);
        }
        if(h[a]==1&&h[b]==3){
            for(auto [l,r]:{pair{24,0},pair{16,24}}){
                for(int j=0;j<2;j++){
                    z[j][a]=min(l*w[star[j][mid]],(r?40:24)*w[star[j][2-b]]);
                    z[j][b]=min(r*w[star[j][mid]],40*w[star[j][2-a]]);
                }
                terms.insert(z);
            }
        }
    }
    return {terms.begin(),terms.end()};
}
