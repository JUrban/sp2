// Independent exact verification of the f802bb2 rounding and cut count statements.
// Use full torus cubes and just one increment order, by permutation symmetry.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using i64=long long;
using edge=array<int,10>;
using pts=array<int,5>;
using profile=array<edge,5>;
using weights=vector<edge>;
array<edge,10> cut;
array<pts,10> endpoints;
int idx[5][5];
void init(){
    int e=0;
    for(int i=0;i<5;i++) for(int j=i+1;j<5;j++){
        idx[i][j]=idx[j][i]=e;
        endpoints[e][i]=endpoints[e][j]=1;
        e++;
    }
    for(int k=0;k<10;k++)
        for(int i=0;i<5;i++) for(int j=i+1;j<5;j++)
            cut[k][idx[i][j]]=endpoints[k][i]^endpoints[k][j];
}
edge relabel(edge w,pts p){
    edge ret{};
    for(int i=0;i<5;i++) for(int j=i+1;j<5;j++)
        ret[idx[p[i]][p[j]]]=w[idx[i][j]];
    return ret;
}
int dot(edge a,edge b){return inner_product(a.begin(),a.end(),b.begin(),0);}
weights expand(weights bank){
    set<edge> all;
    pts p{0,1,2,3,4};
    do {
        for(auto w:bank) all.insert(relabel(w,p));
    }while(next_permutation(p.begin(),p.end()));
    for(auto w:all) for(auto c:cut) assert(dot(w,c)>0);
    return weights(all.begin(),all.end());
}
int tested,kept;
void multisets(weights const& W,edge n,int k,int left,bool single){
    if(k<9){
        for(int h=0;h<=left;h++){
            multisets(W,n,k+1,left-h,single);
            for(int i=0;i<10;i++) n[i]+=cut[k][i];
        }
        return;
    }
    tested++;
    for(int i=0;i<10;i++) n[i]+=left*cut[9][i];
    for(auto w:W){
        int cap=0;
        if(single){
            int tri=max({w[0]+w[1],w[0]+w[4],w[1]+w[4]});
            cap=27*(w[9]+tri)+11*(w[2]+w[3]+w[5]+w[6]+w[7]+w[8]);
        }
        if(9*(dot(n,w)-8*accumulate(w.begin(),w.end(),0))+cap<=0)return;
    }
    assert(single && (n==edge{6,6,7,7,6,7,7,7,7,6}));
    kept++;
}
void counts(weights const& W,bool single){
    tested=kept=0;
    multisets(W,edge{},0,single?11:14,single);
    assert(tested==(single?167960:817190) && kept==int(single));
    cout<<W.size()<<" weights, "<<tested<<" multisets, "<<kept<<" survivors\n";
}
// No convex combination of (a_i,b_i) can have both entries positive.
// A vertex in the positive quadrant or a segment crossing it is fatal.
bool safe(pts a,pts b){
    for(int i=0;i<5;i++) if(a[i]>0){
        if(b[i]>0)return false;
        for(int j=0;j<5;j++) if(b[j]>0 && i64(a[i])*b[j]>i64(b[i])*a[j]) return false;
    }
    return true;
}
bool covered(weights const& W,profile const& s,int scale){
    array<vector<pts>,10> bad;
    int feasible[10]{};
    for(int k=0;k<10;k++){
        for(auto w:W){
            pts a{};
            int ck=dot(w,cut[k])*scale;
            for(int v=0;v<5;v++) a[v]=dot(w,s[v])-ck;
            if(*max_element(a.begin(),a.end())>0)bad[k].push_back(a);
        }
        if(bad[k].empty())return true;
        feasible[k]=31;
        for(auto a:bad[k])for(int j=0;j<5;j++)if(a[j]>0)feasible[k]&=~(1<<j);
    }
    for(int i=0;i<10;i++) for(int j=0;j<i;j++){
        if((feasible[i]|feasible[j])!=31)continue;
        bool good=true;
        for(auto a:bad[i]){
            for(auto b:bad[j]) if(!safe(a,b)){good=false;break;}
            if(!good)break;
        }
        if(good)return true;
    }
    return false;
}
bool split(weights const& W,profile s){
    for(auto& row:s)for(int& x:row)x*=2;
    for(int i=0;i<5;i++)for(int j=0;j<i;j++){
        profile a=s,b=s;
        for(int k=0;k<10;k++)a[i][k]=b[j][k]=(s[i][k]+s[j][k])/2;
        if(covered(W,a,20000)&&covered(W,b,20000))return true;
    }
    return false;
}
int ipow(int x){return x*x*x*x;}
pts decode(int x,int n){
    pts p{};
    for(int j=1;j<5;j++){p[j]=x%n;x/=n;}
    return p;
}
int encode(pts p,int n){
    int x=0;
    for(int j=4;j>0;j--)x=x*n+p[j];
    return x;
}
struct entry{int mask=0; bool loss=false;};
struct test {
    const weights& W;
    const vector<int> F;
    int gamma; // -1 double, -2 three classes, 0 no exception, else gamma in percent
    int n;
    edge distances(pts p)const{
        edge d{};
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
            int u=abs(p[i]-p[j]);d[idx[i][j]]=min(u,n-u);
        }
        return d;
    }
    edge cost(pts p)const{
        edge d=distances(p);
        for(int& x:d)x=F[x];
        return d;
    }
    entry vertex(pts p)const{
        edge q=cost(p);entry a;
        if(gamma<0){
            int L=600-accumulate(q.begin(),q.end(),0);
            assert(L>=0);
            for(int k=0;k<10;k++){
                bool ok=true;int tot=0;
                for(int i=0;i<10;i++)if(!cut[k][i]){tot+=q[i];if(2*q[i]>L)ok=false;}
                if(gamma==-1 && 2*tot>3*L)ok=false;
                if(ok)a.mask|=1<<k;
            }
        }else{
            for(int k=0;k<10;k++){
                bool ok=true;
                for(auto w:W)if(dot(q,w)>10000*dot(cut[k],w)){ok=false;break;}
                if(ok)a.mask|=1<<k;
            }
            if(gamma>0){
                constexpr i64 scale=1000000000;
                i64 loss=6*scale,m=0;
                for(i64 t:distances(p)){
                    // w(t/20)=7t^2/(20(60+4t)), psi(t/20)=60z/(8400+16z)
                    int den=20*(60+4*t);
                    loss-=(7*t*t*scale+den-1)/den;
                    i64 z=t*(20-t);den=8400+16*z;
                    m=max(m,(60*z*scale+den-1)/den);
                }
                // exact upper interpolation error 11/3200
                a.loss=(loss-m)*3200>=scale*(32*gamma+11);
            }
        }
        return a;
    }
    void run()const{
        assert(int(F.size())*2==n+2);
        // Precompute sorted-vertex answers, relabel explicitly at every unsorted vertex.
        vector<entry> db(ipow(n+1));
        for(int key=0;key<int(db.size());key++){
            pts p=decode(key,n+1);
            if(!is_sorted(p.begin(),p.end()))continue;
            entry e=vertex(p);
            pts perm{0,1,2,3,4};
            do{
                pts pp{};entry ep;ep.loss=e.loss;
                for(int i=0;i<5;i++)pp[perm[i]]=p[i];
                for(int j=0;j<10;j++)if(e.mask&(1<<j)){
                    int i=0,l=4;
                    while(!endpoints[j][i])i++;
                    while(!endpoints[j][l])l--;
                    ep.mask|=1<<idx[perm[i]][perm[l]];
                }
                db[encode(pp,n+1)]=ep;
            }while(next_permutation(perm.begin()+1,perm.end()));
        }
        int common=0,loss=0,pairs=0,splits=0;
        for(int k=0;k<ipow(n);k++){
            pts p=decode(k,n);
            int mask=1023;bool all=true;
            for(int i=0;i<5;i++){
                if(i)p[i]++;
                auto x=db[encode(p,n+1)];mask&=x.mask;all &= x.loss;
            }
            if(mask){common++;continue;}
            if(all){assert(gamma>0);loss++;continue;}
            assert(gamma>=0);
            profile s{};
            for(int i=4;i>=0;i--){s[i]=cost(p);if(i)p[i]--;}
            if(covered(W,s,10000)){pairs++;continue;}
            assert(split(W,s));splits++;
        }
        assert(common+loss+pairs+splits==ipow(n));
        cout<<"gamma "<<gamma<<" vertices passed via simplex counts "<<common<<" "<<loss<<" "<<pairs<<" "<<splits<<endl;
    }
};
int main(){
    init();
    weights weak=expand({{0,0,0,0,1,1,1,1,1,1},{0,1,1,1,1,1,1,1,1,4},
                         {1,1,0,1,0,1,1,1,1,1},{1,1,1,0,1,1,3,1,2,2}});
    weights strong=expand({{0,0,0,0,1,1,1,1,1,1},{2,2,8,4,10,5,9,5,9,18},
                           {1,1,0,2,0,1,2,1,2,2},{2,3,3,0,3,3,8,8,5,5},
                           {1,1,1,1,1,1,1,1,1,3},{1,1,1,1,0,2,1,1,2,2}});
    weights one=expand({{0,0,0,0,1,1,1,1,1,1},{7,3,3,3,3,3,3,2,2,0},
                        {2,2,2,5,2,2,5,2,2,2},{11,4,4,3,4,4,3,4,8,8},
                        {3,1,1,2,1,1,2,1,3,3},{1,1,2,2,1,2,2,2,2,5},
                        {2,2,4,4,2,4,4,1,1,6},{9,9,4,3,9,4,3,16,5,8}});
    assert(one.size()==225 && weak.size()==110 && strong.size()==210);
    counts(one,true);counts(weak,false);counts(strong,false);
    test{one,{0,1,4,9,17,26,37,50,69,91,100},-1,20}.run();
    test{one,{0,1,4,9,16,25,36,49,69,91,100},-2,20}.run();
    auto make=[](initializer_list<int> tail){
        vector<int> F;
        for(int k=0;k<=20-int(tail.size());k++)F.push_back(25*k*k);
        F.insert(F.end(),tail);return F;
    };
    test{one,make({3035,3650,4325,5050,6050,7400,8300,8950,9500,10000}),0,40}.run();
    test{weak,make({4260,5000,6050,7300,8200,8950,9500,10000}),20,40}.run();
    test{strong,make({4260,5000,6000,7210,8200,8900,9500,10000}),33,40}.run();
    test{strong,make({4260,4950,5950,7120,8250,8900,9500,10000}),50,40}.run();
    test{strong,make({4260,4950,5890,7000,8250,8900,9500,10000}),0,40}.run();
}
