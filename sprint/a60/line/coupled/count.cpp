#include "mesh.hpp"
int key[5][5];
vec cuts[10];
vector<vec> W;
vector<array<int,10>> mapweight;
template<class T>T remap(T v,const vec &p){
    T a;
    for(int e=0;e<10;e++)a[e]=v[p[e]];
    return a;
}
vec numbering(array<int,5> labels){
    vec r;
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)r[key[i][j]]=key[labels[i]][labels[j]];
    return r;
}
void makeweights(){
    vec start[]={
        {0,0,0,0,1,1,1,1,1,1},
        {7,3,3,3,3,3,3,2,2,0},
        {2,2,2,5,2,2,5,2,2,2},
        {11,4,4,3,4,4,3,4,8,8},
        {3,1,1,2,1,1,2,1,3,3},
        {1,1,2,2,1,2,2,2,2,5},
        {2,2,4,4,2,4,4,1,1,6},
        {9,9,4,3,9,4,3,16,5,8}
    };
    int j=0;
    for(int i=0;i<5;i++)for(int a=i+1;a<5;a++)key[i][a]=key[a][i]=j++;
    set<vec> all;
    array<int,5> p={0,1,2,3,4};
    do{
        for(auto w:start)all.insert(remap(w,numbering(p)));
    }while(next_permutation(p.begin(),p.end()));
    W.assign(all.begin(),all.end()); assert(W.size()==225);
    mapweight.resize(W.size());
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
        int e=key[i][j];
        array<int,5> r;
        int n=0;
        for(int a=0;a<5;a++)if(a!=i&&a!=j)r[n++]=a;
        r[3]=i;r[4]=j;
        for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)
            cuts[e][key[a][b]]=(a==i||a==j)!=(b==i||b==j);
        for(int s=0;s<(int)W.size();s++){
            auto w=remap(W[s],numbering(r));
            auto u=lower_bound(W.begin(),W.end(),w);
            assert(u!=W.end()&&*u==w&&dot(W[s],cuts[e])>0);
            mapweight[s][e]=u-W.begin();
        }
    }
}
Z cap(const vec &w,bool H){
    Z ans=w[9]+w[0]+w[1]+w[4]-min({w[0],w[1],w[4]});
    ans*=H?4*K:3*K;
    for(auto &s:star)for(int e:s)ans+=(H?2*K:11*K/9)*w[e];
    return ans;
}
Z refineT(const vec &w,int mode){
    Z base=cap(w,false);
    tri a={w[0],w[1],w[4]};
    Z small=*min_element(a.begin(),a.end());
    if(mode==3){
        Z b=0;
        for(auto &s:star)b+=min({w[s[0]],w[s[1]],w[s[2]]});
        return base-(2*K/3)*min(small,b);
    }
    // If designated weight exceeds the minimum, put 3/8 there and deduct it elsewhere.
    return base-(21*K/8)*(a[mode]-small);
}
using costs=array<Z,225>;
struct pattern{
    tri h;
    six bins;
    costs bound;
    pattern(const tri &p,const six &m):h(p),bins(m){}
};
vector<pattern> rows;
void addH(const tri &h){
    const int first=rows.size();
    for(int x=0;x<=4-h[0];x++)for(int y=0;y<=4-h[1];y++)for(int z=0;z<=4-h[2];z++)
        rows.emplace_back(h,six{x,4-h[0]-x,y,4-h[1]-y,z,4-h[2]-z});
    for(int j=0;j<225;j++){
        vec w=W[j];
        Z X=4*w[9];
        for(int i=0;i<3;i++)X+=h[i]*w[A[i]]+2*(w[star[0][i]]+w[star[1][i]]);
        X*=K;
        for(int a=first;a<(int)rows.size();a++)rows[a].bound[j]=(1LL<<60);
        for(const auto &z:multipliers(w,h)){
            auto d=maxima(w,z,h);
            Z Zsum=0;for(auto u:z)for(Z t:u)Zsum+=t;
            for(int a=first;a<(int)rows.size();a++){
                auto &r=rows[a];
                Z err=inner_product(d.begin(),d.end(),r.bins.begin(),-2*scale*Zsum);
                Z m=X+9*err;
                for(int i=0;i<3;i++)if(!(h[i]%2)&&r.bins[2*i+1]==1){
                    bool four=true;
                    for(int e=0;e<10;e++)if(w[e]!=(e==9||e==A[i]||e==star[0][U[i]]
                       ||e==star[1][U[i]]||e==star[0][J[i]]||e==star[1][J[i]]))four=false;
                    if(four)m=min(m,X);
                }
                r.bound[j]=min(r.bound[j],m);
            }
        }
    }
}
void multicuts(int n,int j,vec v,vector<vec> &out){
    if(n==0){out.push_back(v);return;}
    for(int i=j;i<10;i++){
        vec a=v;
        for(int e=0;e<10;e++)a[e]+=cuts[i][e];
        multicuts(n-1,i,a,out);
    }
}
// Testing the unscaled proofs corresponds to threshold 1 in integer units.
// Near span 1/2 allow slack 1/300 and identify both tight K4 bounds.
bool relaxed;
Z threshold;
template<class F> void tight(int T,int mode,F score){
    assert(mode==3);
    int seen=0;
    for(int j=0;j<225;j++){
        vec w=W[mapweight[j][T]];
        for(int k=3;k<=4;k++){
            bool equal=true;
            for(int i=0;i<5;i++)for(int l=0;l<i;l++)
                if(w[key[i][l]]!=int(i!=k&&l!=k))equal=false;
            if(equal){
                assert(refineT(w,mode)==9*K&&score(j)==0);
                seen++;
            }
        }
    }
    assert(seen==2);
}
void Tonly(){
    vector<vec> s;vec v;v.fill(-8);
    multicuts(11,0,v,s);assert(s.size()==167960);
    int kept=0,ties=0;
    for(auto &n:s){
        bool possible=true;
        for(auto &w:W)if(K*dot(n,w)+cap(w,false)<threshold){possible=false;break;}
        if(!possible)continue;
        kept++;
        for(int mode=0;mode<4;mode++){
            auto score=[&](int j){return K*dot(n,W[j])+refineT(W[j],mode);};
            bool ok=true;
            for(int i=0;i<225;i++)if(score(i)<threshold){ok=false;break;}
            if(ok){ties++;tight(9,mode,score);}
        }
    }
    assert(kept==25&&ties==1);
    cout<<"T only: "<<kept<<" crude survivors, both K4 tight in "<<ties<<" case"<<endl;
}
void HT(){
    vector<vec> s;
    vec v;v.fill(-8);
    multicuts(7,0,v,s);assert(s.size()==11440);
    vector<costs> left;vector<pair<int,int>> labels;
    for(int p=0;p<10;p++){
        int hits=0;
        for(const auto &n:s){
            bool ok=true;
            costs base;
            for(int j=0;j<225;j++){
                base[j]=K*dot(n,W[j]);
                if(base[j]+cap(W[j],true)+cap(W[mapweight[j][p]],false)<threshold){ok=false;break;}
            }
            if(!ok)continue;
            hits++;
            for(int a=0;a<4;a++){
                costs t=base;
                for(int j=0;j<225;j++)t[j]+=refineT(W[mapweight[j][p]],a);
                left.push_back(t);labels.emplace_back(p,a);
            }
        }
        cout<<"T outside pair index "<<p<<" retained "<<hits<<" / "<<s.size()<<endl;
    }
    assert(left.size()==(relaxed?13260:8580));
    int total=0,allties=0;
    for(tri h:{tri{0,4,4},tri{1,3,4},tri{2,2,4},tri{2,3,3}}){
        addH(h);
        Z worst=-(1LL<<60);
        int count=0,ties=0;
        for(auto &row:rows)if(row.h==h)for(auto &u:left){
            Z m=(1LL<<60);
            for(int j=0;j<225;j++)m=min(m,row.bound[j]+u[j]);
            assert(m<=0);
            worst=max(worst,m);
            count++;
            if(!m)ties++;
            if(relaxed&&m>=threshold){
                auto [T,a]=labels[&u-left.data()];
                tight(T,a,[&](int j){return row.bound[j]+u[j];});
                allties++;
            }
        }
        total+=count;
        cout<<"H pattern "<<h[0]<<h[1]<<h[2]<<" count "<<count<<" max min "<<worst<<" / "<<K
            <<" ties "<<ties<<" distinct stars in cache "<<cache.size()<<endl;
    }
    assert(total==(relaxed?450840:291720));
    if(relaxed){assert(allties==16);cout<<"Both K4 tight in "<<allties<<" cases"<<endl;}
    cout<<"All "<<total<<" tests passed"<<endl;
}
void HHT(){
    int fixed=rows.size();
    vector<tri> types={{0,4,4},{1,3,4},{2,2,4},{2,3,3}};
    for(auto h:types)while(next_permutation(h.begin(),h.end()))addH(h);
    assert(rows.size()==126&&fixed==34);
    cout<<"H+H+T stars "<<cache.size()<<endl;
    vector<vec> s;
    vec v;v.fill(-8);
    multicuts(3,0,v,s);assert(s.size()==220);
    Z count=0,ties=0,worst=-(1LL<<60);
    for(int H=0;H<10;H++)for(int T=0;T<10;T++){
        costs raw;
        array<costs,4> TP;
        vector<costs> HP(rows.size());
        for(int j=0;j<225;j++){
            auto &wt=W[mapweight[j][T]];
            int ij=mapweight[j][H];
            raw[j]=cap(wt,false)+cap(W[j],true)+cap(W[ij],true);
            for(int k=0;k<4;k++)TP[k][j]=refineT(wt,k);
            for(int b=0;b<126;b++)HP[b][j]=rows[b].bound[ij];
        }
        for(const auto &n:s){
            bool ok=true;
            costs base;
            for(int j=0;j<225;j++){
                base[j]=K*dot(n,W[j]);
                if(base[j]+raw[j]<threshold){ok=false;break;}
            }
            if(!ok)continue;
            for(int k=0;k<4;k++)for(int a=0;a<fixed;a++){
                costs c;
                for(int j=0;j<225;j++)c[j]=base[j]+TP[k][j]+rows[a].bound[j];
                for(int b=0;b<126;b++){
                    count++;
                    Z m=1LL<<60;
                    for(int j=0;j<225&&m>=min(threshold,worst);j++)m=min(m,c[j]+HP[b][j]);
                    worst=max(worst,m);
                    assert(m<=0);
                    if(relaxed&&m>=threshold){
                        tight(T,k,[&](int j){return c[j]+HP[b][j];});
                        ties++;
                    }
                }
            }
        }
    }
    assert(count==(relaxed?110475792:79990848));
    if(relaxed){assert(ties==16);cout<<"Both K4 tight in "<<ties<<" cases"<<endl;}
    cout<<"HHT "<<count<<" tests passed, max min "<<worst<<" / "<<K<<endl;
}
int main(int argc,char **argv){
    relaxed=argc>1;
    if(relaxed)assert(argc==2&&string(argv[1])=="near");
    threshold=relaxed? -K/300:1;
    makegrid();makeweights();
    for(auto &w:W)assert(accumulate(w.begin(),w.end(),0LL)<=72);
    if(relaxed)Tonly();
    HT();HHT();
}
