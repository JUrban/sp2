#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using vec=array<int,5>;
int k,h,l;
vec missing,single,degree;
vector<int> lines,triples;
long long visits,valid,high,cutchecks;
int pc(int x){return __builtin_popcount(x);}
int idx[5][5];
int cuts[10][10];
int need[10],ncut[10],need4[5];
void round4(int used,int first){
    if(used<10){
        for(int j=first;j<10;j++){
            for(int i=0;i<10;i++)ncut[i]+=cuts[j][i];
            round4(used+1,j);
            for(int i=0;i<10;i++)ncut[i]-=cuts[j][i];
        }
        return;
    }
    cutchecks++;
    for(int i=0;i<10;i++)if(ncut[i]<need[i])return;
    for(int a=0;a<5;a++){
        int n=60;
        for(int i=0;i<5;i++)if(i!=a)n-=ncut[idx[a][i]];
        if(450*n<need4[a])return;
    }
    for(int a=0;a<5;a++)for(int b=0;b<a;b++)for(int c=0;c<b;c++){
        int i=idx[a][b],j=idx[b][c],t=idx[c][a];
        if(need[i]==4&&need[j]==4&&need[t]==4&&ncut[i]+ncut[j]+ncut[t]<16)return;
    }
    assert(false);
}
void evaluate(){
    visits++;
    int mult[5][5]{};
    int remainder[5]{k,k,k,k,k};
    // Removing label i makes every axis formerly missing only i common.
    for(int i=0;i<5;i++){
        remainder[i]-=missing[i];
        if(missing[i]==single[i]&&missing[i]<=3&&remainder[i]<=3)return;
    }
    for(int s:lines){
        for(int i=0;i<5;i++){
            int n=0;
            if(!(s>>i&1)){
                for(int t:lines)n+=((t>>i&1)&&(s&t));
                if(n>k-2)return;
            }else for(int j=0;j<5;j++)mult[i][j]+=s>>j&1;
        }
    }
    int budget=-450*(6*k-4);
    for(int a=0;a<5;a++)need4[a]=450*48;
    for(int s:lines){
        budget+=450*(pc(s)*pc(s)/4);
        for(int a=0;a<5;a++){
            int n=pc(s&~(1<<a));
            need4[a]-=450*(n*n/4);
        }
    }
    for(int i=0;i<5;i++)for(int j=0;j<i;j++){
        int r=k-mult[i][j],price=150*r;
        if(r==1)return;
        if(r==2||r==3||r==4){
            int in_i=0,in_j=0;
            for(int s:lines){
                if((s>>i&1)&&!(s>>j&1))in_i|=s;
                if((s>>j&1)&&!(s>>i&1))in_j|=s;
            }
            bool zero=in_i&in_j;
            if(r==4){price=zero?600:648;}else if(r==2){
                if(zero)return;
                price=180;
            }else{
                bool contract=(in_i==(31^(1<<j))&&remainder[j]<=3)||
                              (in_j==(31^(1<<i))&&remainder[i]<=3);
                price=(zero||contract)?375:550;
            }
        }
        budget+=price;
        need[idx[i][j]]=(450*(8-(4-r))-225-price+449)/450;
        for(int a=0;a<5;a++)if(a!=i&&a!=j)need4[a]-=price;
    }
    valid++;
    if(budget<=0)return;
    high++;
    if(k>4){
        assert(k==5&&budget==46);
        bool hit=false;
        for(int b=2;b<31;b+=2)if(pc(b)==2){
            int c=30^b;
            vector<int> want={30,30,1,1,1,1,1|b,b,b,c,c,c};
            auto v=lines;
            sort(v.begin(),v.end());sort(want.begin(),want.end());
            if(v==want)hit=true;
        }
        assert(hit);return;
    }
    assert(budget<=450);
    round4(0,0);
}
void pairs(int i,int next){
    if(i==5){evaluate();return;}
    if(!degree[i]){pairs(i+1,i+2);return;}
    degree[i]--;
    for(int j=next;j<5;j++)if(degree[j]){
        degree[j]--;lines.push_back((1<<i)|(1<<j));
        pairs(i,j);
        lines.pop_back();degree[j]++;
    }
    degree[i]++;
}
void tri(int pos,int n){
    if(n==0){pairs(0,1);return;}
    for(int j=pos;j<(int)triples.size();j++){
        int s=triples[j];bool ok=true;
        for(int i=0;i<5;i++)if((s>>i&1)&&!degree[i])ok=false;
        if(!ok)continue;
        for(int i=0;i<5;i++)degree[i]-=s>>i&1;
        lines.push_back(s);tri(j,n-1);lines.pop_back();
        for(int i=0;i<5;i++)degree[i]+=s>>i&1;
    }
}
void sing(int i,int rem){
    if(i==5){
        if(rem)return;
        lines.clear();
        for(int j=0;j<5;j++){
            degree[j]=k-h+missing[j]-single[j];
            if(degree[j]<0)return;
            for(int t=0;t<missing[j];t++)lines.push_back(31^(1<<j));
            for(int t=0;t<single[j];t++)lines.push_back(1<<j);
        }
        for(int n=0;n<=k-h;n++){
            int left=accumulate(degree.begin(),degree.end(),0)-3*n;
            if(left>=0&&!(left%2))tri(0,n);
        }
        return;
    }
    for(int a=0;a<=rem;a++){
        single[i]=missing[i]+a;
        if(missing[i]==1&&!a)continue;
        sing(i+1,rem-a);
    }
}
void miss(int i,int rem){
    if(i==5){
        if(!rem)sing(0,l);
        return;
    }
    for(int a=0;a<=rem && (!i||a<=missing[i-1]);a++){
        missing[i]=a;miss(i+1,rem-a);
    }
}
int main(){
    int next=0;
    for(int i=0;i<5;i++)for(int j=0;j<i;j++)idx[i][j]=idx[j][i]=next++;
    for(int i=0;i<5;i++)for(int j=0;j<i;j++)for(int a=0;a<5;a++)for(int b=0;b<a;b++)
        cuts[idx[i][j]][idx[a][b]]=(a==i||a==j)!=(b==i||b==j);
    for(int s=1;s<31;s++)if(pc(s)==3)triples.push_back(s);
    for(k=4;k<=8;k++){
        visits=valid=high=cutchecks=0;
        for(h=0;h<k;h++)
            for(l=0;3*k-h+l<18;l++)miss(0,h);
        cout<<k<<" enumerated "<<visits<<" valid "<<valid<<" excess "<<high
            <<" cut multisets "<<cutchecks<<endl;
        assert(cutchecks==92378*(k==4?high:0));
    }
}
