// Independent integer box check. All bounds below use units of 2^-48.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <array>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <bit>
#include <cmath>

namespace {
using namespace std;
using Z=int64_t;
using W=__int128_t;
constexpr int B=48;
constexpr Z U=Z(1)<<B;
constexpr Z L=(Z(1)<<62)-1;
constexpr W U2=W(U)*U;
void check(bool a){if(!a)throw runtime_error("invalid input or arithmetic");}
struct Refine{int axis=-1;};
inline Z valid(W n){if(n>L||n< -L)throw Refine{};return Z(n);}
struct Interval{
    Z a=0,b=0;
    Interval()=default;
    Interval(int n):a(valid(W(n)*U)),b(a){}
    Interval(Z l,Z h):a(valid(l)),b(valid(h)){}
    Z middle()const{return (a+b)>>1;}
    Z mag()const{return max(b,-a);}
    Z width()const{return b-a;}
    static Interval singleton(Z a){return Interval(a,a);}
    static Interval floor_value(Z a){check(abs(a)<L);return Interval(a,a+1);}
};
using I=Interval;
I hull(I a,I b){return {min(a.a,b.a),max(a.b,b.b)};}
I operator-(I a){return {-a.b,-a.a};}
I operator+(I a,I b){return {a.a+b.a,a.b+b.b};}
I operator-(I a,I b){return {a.a-b.b,a.b-b.a};}
I operator*(I a,I b){
    W e=W(a.a)*b.a,f=W(a.a)*b.b,g=W(a.b)*b.a,h=W(a.b)*b.b;
    return {valid(min(min(e,f),min(g,h))>>B),valid(-((-max(max(e,f),max(g,h)))>>B))};
}
I inverse(I a){
    if(a.a<=0)throw Refine{};
    return {valid(U2/a.b),valid((U2+a.a-1)/a.a)};
}
Z root(Z z){
    if(z<=0)throw Refine{};
    const W target=W(z)*U;
    // Integer certificate of floor sqrt, independent of the seed.
    Z v=Z(sqrt(double(target)));
    check(v>0&&v<Z(1)<<58);
    while(W(v)*v>target)--v;
    while(W(v+1)*(v+1)<=target)++v;
    return v;
}
I sqrt_i(I a){return {root(a.a),root(a.b)+1};}
I max_two(I x,I y){return {max(x.a,y.a),max(x.b,y.b)};}
using Box=array<I,3>;
struct Jet{
    I v,p;
    Box grad;
    Jet()=default;
    Jet(I x):v(x),p(x){}
    Jet(int x):Jet(I(x)){}
    Jet(I x,int i):v(x),p(I::singleton(x.middle())){grad[i]=1;}
    void tighten(const Box &rad){
        I x=p;
        for(int i=0;i<3;i++)x=x+grad[i]*rad[i];
        v=I(max(x.a,v.a),min(x.b,v.b));
        check(v.a<=v.b);
    }
};
using J=Jet;
J operator-(const J &x){
    J r;r.v=-x.v;r.p=-x.p;
    for(int i=0;i<3;i++)r.grad[i]=-x.grad[i];
    return r;
}
J operator+(const J &x,const J &y){
    J r;r.v=x.v+y.v;r.p=x.p+y.p;
    for(int i=0;i<3;i++)r.grad[i]=x.grad[i]+y.grad[i];
    return r;
}
J operator-(const J &x,const J &y){return x+(-y);}
J operator*(const J &x,const J &y){
    J r;r.v=x.v*y.v;r.p=x.p*y.p;
    for(int i=0;i<3;i++)r.grad[i]=x.grad[i]*y.v+x.v*y.grad[i];
    return r;
}
J recip(const J &x){
    J r;r.v=inverse(x.v);r.p=inverse(x.p);
    for(int i=0;i<3;i++)r.grad[i]=-(x.grad[i]*(r.v*r.v));
    return r;
}
J operator/(const J &x,const J &y){return x*recip(y);}
J both(const J &x,const J &y){
    J r;r.v=hull(x.v,y.v);r.p=hull(x.p,y.p);
    for(int i=0;i<3;i++)r.grad[i]=hull(x.grad[i],y.grad[i]);
    return r;
}
J larger(const J &x,const J &y){
    if(x.v.a>=y.v.b)return x;
    if(y.v.a>=x.v.b)return y;
    J r=both(x,y);r.v=max_two(x.v,y.v);r.p=max_two(x.p,y.p);
    return r;
}
J sq(const J &a){return a*a;}
int estimate(const Box &rad,const Box &grad){
    int i=-1;
    W mx=-1;
    for(int j=0;j<3;j++){
        if(rad[j].width()==0)continue;
        W score=W(rad[j].width())*grad[j].mag();
        if(score>mx){i=j;mx=score;}
    }
    return mx>0?i:-1;
}

struct Source{
    FILE *f;
    explicit Source(const char *s):f(fopen(s,"rb")){check(f&&endian::native==endian::little);}
    Z unit(){Z v;check(fread(&v,8,1,f)==1&&v> -L&&v<L);return v;}
    int size(int lim){Z v=unit();check(v>0&&v<=lim);return int(v);}
    I real(){return I::floor_value(unit());}
    void finish(){check(fgetc(f)==EOF&&!ferror(f));fclose(f);}
};
struct Polynomial{
    int n;
    vector<int> degree;
    vector<Z> low;
    Z tail=0;
    array<Z,3> dt{};
    void build(const Z *data,int N,int M){
        n=N;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            const Z *row=data+(i*n+j)*55*M;
            int k=M-1;
            // Each omitted term has absolute value at most |c|+1
            // on the unit box. Include the same bound times each power
            // for the corresponding derivative.
            while(k>=0&&abs(row[k])<=8){
                Z e=abs(row[k])+1;
                tail+=e;dt[0]+=e*i;dt[1]+=e*j;dt[2]+=e*k;
                --k;
            }
            degree.push_back(k);
            for(;k>=0;k--)low.push_back(row[k]);
        }
    }
    J value(const J &x,const J &y,const J &z)const{
        check(x.v.mag()<=U&&y.v.mag()<=U&&z.v.mag()<=U);
        const Z *ptr=low.data();
        // Stored coefficients run forward in i,j and downward in k.
        // Consume from the end of each angle row in descending i,j.
        size_t used=low.size();
        I f,c,g[3];
        for(int i=n-1;i>=0;i--){
            I fy,cy,gy,gz;
            for(int j=n-1;j>=0;j--){
                I a,b,d;
                int k=degree[i*n+j];
                used-=k+1;
                for(int l=0;l<=k;l++){
                    I v=I::floor_value(ptr[used+l]);
                    d=d*z.v+a;
                    a=a*z.v+v;
                    b=b*z.p+v;
                }
                gy=gy*y.v+fy;gz=gz*y.v+d;
                fy=fy*y.v+a;cy=cy*y.p+b;
            }
            g[0]=g[0]*x.v+f;
            g[1]=g[1]*x.v+gy;g[2]=g[2]*x.v+gz;
            f=f*x.v+fy;c=c*x.p+cy;
        }
        check(used==0);
        J a;a.v=f+I(-tail,tail);a.p=c+I(-tail,tail);
        for(int i=0;i<3;i++)g[i]=g[i]+I(-dt[i],dt[i]);
        for(int i=0;i<3;i++)a.grad[i]=g[0]*x.grad[i]+g[1]*y.grad[i]+g[2]*z.grad[i];
        return a;
    }
};
struct Table{
    int h;
    vector<Polynomial> coeff;
    explicit Table(Source &src){
        int n=src.size(32),m=src.size(80);
        h=src.size(20);
        size_t size=n*n*m*55;
        vector<Z> data(size);
        for(int i=0;i<=h;i++)for(int j=i;j<=h;j++){
            check(fread(data.data(),8,size,src.f)==size);
            for(auto z:data)check(z> -L&&z<L);
            for(int k=0;k<55;k++){
                coeff.emplace_back();
                coeff.back().build(data.data()+k*m,n,m);
            }
        }
    }
    J evaluate(J x,J y,J z,const Box &rad)const{
        int u=clamp(int((x.v.middle()+U/2)>>B),0,h);
        int v=clamp(int((y.v.middle()+U/2)>>B),0,h);
        int w=clamp(int((z.v.middle()+U/2)>>B),-32,22);
        if(u>v){swap(x,y);swap(u,v);}
        x=x-u;y=y-v;z=z-w;
        for(auto p:{&z,&x,&y}){
            if(p->v.mag()>U)throw Refine{estimate(rad,p->grad)};
        }
        int index=(u*(h+1)-u*(u-1)/2+v-u)*55+w+32;
        return coeff.at(index).value(x,y,z);
    }
};
// The regular part uses a local polynomial upper bound for H.
#ifdef DIAMOND
#include "diamond_fixed.h"
#endif
struct Test{
    I T,cap,eps,D,Rmax,capmax;
    vector<vector<Z>> H;
    vector<Table> P;
    long long count=0,split=0,coarse=0,mono=0,depth=0;
    int mode,part=0,total=1;
    int roots=0;
    double start=clock()/double(CLOCKS_PER_SEC);
    Test(Source &src,int which):T(src.real()),cap(src.real()),eps(src.real()),mode(which){
        Rmax=sqrt_i(T);capmax=sqrt_i(cap);D=Rmax-I(1);
        for(int i=24;i<=72;i++){
            int n=src.size(240);
            H.emplace_back(n);
            for(auto &a:H.back())a=src.unit();
        }
        P.emplace_back(src);P.emplace_back(src);src.finish();
    }
    void progress()const{
        printf("case %d nodes %lld splits %lld coarse %lld monotone %lld maxdepth %lld seconds %.2f\n",mode,count,split,coarse,mono,depth,clock()/double(CLOCKS_PER_SEC)-start);
        fflush(stdout);
    }
    J K(const J &x,const J &y,J t,const Box &rad)const{
        t.tighten(rad);
        J a=32*(x-1),b=32*(y-1),z=32*t;
        if(max(x.v.a,y.v.a)>=capmax.b)return P[0].evaluate(a,b,z,rad);
        if(max(x.v.b,y.v.b)<=capmax.a)return P[1].evaluate(a,b,z,rad);
        J off=P[0].evaluate(a,b,z,rad),on=P[1].evaluate(a,b,z,rad);
        J r=both(off,on);
        if(max(x.p.a,y.p.a)>=capmax.b)r.p=off.p;
        if(max(x.p.b,y.p.b)<=capmax.a)r.p=on.p;
        return r;
    }
    J coupon(const J &r,const J &s,J d,const Box &rad)const{
        J h=r+s-2;
        if(h.v.a>=eps.b)return 0;
        d.tighten(rad);
        J dx=16*d;
        int n=clamp(int((dx.v.middle()+U/2)>>B),24,72);
        dx=dx-n;
        if(dx.v.mag()>U)throw Refine{estimate(rad,dx.grad)};
#ifdef ADAPTIVE
        J D=(d-2)/2;
#if TRACE_SHARES>=2
        static_assert(0<ADAPTIVE && ADAPTIVE<=25000);
        J a=(J(ADAPTIVE/1000)+J(ADAPTIVE%1000)/1000)/1000;
        J f=-larger(-1,-larger(0,(larger(D,-D)-J(26)/1000)/(J(24)/1000)));
#else
        static_assert(0<ADAPTIVE && ADAPTIVE<=9000);
        J a=J(ADAPTIVE)/1000/1000;
        J f=-larger(-1,-larger(0,(100*larger(D,-D)-1)/4));
#endif
        J E=a+f*(J(eps)-a);
        // Keep the square of the reciprocal inside the arithmetic range.
        J w=larger(0,1-(100*h)/(100*E));
        J A=larger(0,D);
#if TRACE_SHARES<2
        J rise=D*J(inverse(8*a.v))-J(3)/160;
        A=larger(A,-larger(-rise,J(-1)/16));
#endif
#ifdef TRACE_SHARES
#if TRACE_SHARES==3
        A=larger(A,-larger(J(-1)/30,-6*(D+J(63)/2500)));
        J C=30;
        J K=J(ADAPTIVE<=16000?233:218)/10;
#else
        J C=30+J(TRACE_SHARES==1?3:7)/50;
        J K=J(TRACE_SHARES==1?247:219)/10;
#endif
        for(int j:{30,26,22,18,16}){
            J t=(2*j-C)/j/j+(K/j/j)*J(inverse(a.v))*D;
            A=larger(A,-larger(-t,J(-1)/16));
        }
#endif
        for(int i=1;i<=15;i++){
            J t=(1+(D-J(1)/(i+1))*J(inverse(eps)))/(i+1);
            A=larger(A,-larger(-t,J(-1)/i));
        }
        for(int j:{33,40,50,60,75,100,125,150}){
            J b=J(j)/100;
            J k=(1+15*sq(b)-(1-D)*(1-2*b+15*sq(b)))/(15*sq(1+b));
            A=larger(A,k);
        }
#else
        // eps is independent of every box coordinate. Avoid forming its reciprocal squared.
        J a=h*J(inverse(eps));
        J w=larger(0,1-sq(a));
        J g=(J(2)+J(eps)-d/2)/(1-sq(J(eps))/J(T));
        J A=larger(0,larger(1-g,(15-14*g)/30));
        for(int j:{25,33,40,50,75,100,200,400}){
            J b=J(j)/100;
            A=larger(A,(1+15*sq(b)-g*(1-2*b+15*sq(b)))/(15*sq(1+b)));
        }
#ifdef INTEGER_SHARES
        J deficit=(d-2)/2;
        A=larger(A,deficit-6*sq(J(eps)));
        for(int n=1;n<10;++n){
            J ramp=32*(deficit-J(eps))-J(31)/(n+1);
            A=larger(A,-larger(-ramp,J(-1)/n));
        }
#ifdef OBTUSE_SHARES
        J rise=8*(deficit-J(eps)*(1+J(eps)));
        A=larger(A,-larger(J(-1)/16,-rise));
#ifdef RANK_SHARES
        J proj=16*deficit-J(119)/2000;
        A=larger(A,-larger(-proj,J(-1)/16));
        const int extra[][2]={{3,12},{4,16},{4,32},{4,60},{15,3},{15,8},{15,12}};
        for(auto [count,price]:extra){
            J q=J(price)/4;
            J val=q*deficit+(1-q)/(count+1)-(count+1)*sq(q*J(eps))/4;
            A=larger(A,-larger(-val,J(-1)/count));
        }
#endif
        constexpr int slopes[]={0,112,64,40,28,21,16,13,11,9,8,7,6,6,5,5};
        for(int i=1;i<=15;i++){
            int q=slopes[i];
            J a=q*deficit+J(1-q)/(i+1)-sq(J(eps))*q*q*(i+1)/4;
            A=larger(A,-larger(J(-1)/i,-a));
            if(i>=10){
                J b=32*(deficit-J(eps))-J(31)/(i+1);
                A=larger(A,-larger(J(-1)/i,-b));
            }
        }
#endif
#ifdef WEIGHTED_SHARES
        for(int t:{33,40,50,60,75,100,125,150}){
            J b=J(t)/100;
            J B=(2*b+deficit*(1-2*b+15*sq(b)))/(15*sq(1+b));
            A=larger(A,B-(t<100?1:2)*sq(J(eps)));
        }
#endif
#endif
#endif
        A=-larger(-1,-A);
        J p;
        for(auto it=H[n-24].rbegin();it!=H[n-24].rend();++it)p=p*dx+J(I::singleton(*it));
        return 2*w*A*(-larger(0,-p));
    }
    J expr(const Box &b,const Box &rad)const{
        J x(b[0],0),y(b[1],1),z(b[2],2);
        if(!mode){
            J R=J(Rmax)-J(D)*x,S=J(Rmax)-J(D)*x*y,A=J(Rmax)-J(D)*x*y*z;
            auto edge=[&](const J &j,const J &k,const J &l){
                J t=(sq(j)+sq(k)-sq(l))/(2*j*k);
                J a=K(j,k,t,rad);
#ifdef DIAMOND
                a=a+four_point(sq(j),sq(k),sq(l),T,rad);
#endif
                return (J(Rmax)+j)*(J(Rmax)+k)*a;
            };
            return edge(R,S,A)+z*edge(R,A,S)+y*z*edge(S,A,R);
        }
        J R=1+J(D)*x,S=1+J(D)*y;
        J r=sq(R),s=sq(S);
        J t=(1+(r+s-J(T))/(2*R*S))*z-1;
        J v=K(R,S,t,rad);
#ifdef DIAMOND
        v=v+four_point(r,s,r+s-2*R*S*t,T,rad);
#endif
        v.tighten(rad);
        if(v.v.b<=0)return v;
        return v+coupon(r,s,r+s-2*R*S*t,rad);
    }
    void visit(Box b,int level){
        // Each worker repeats exactly the levels above this cut. All
        // decisions depend only on integer data at the node. Enumeration
        // up to the cut is thus independent of the worker number.
        if(level==12 && (roots++)%total!=part)return;
        ++count;if(count%100000==0)progress();
        if(level>depth)depth=level;
        Box rad;
        int axis=-1;
        for(int i=0;i<3;i++)rad[i]=b[i]-I::singleton(b[i].middle());
        try{
            J q=expr(b,rad);
            q.tighten(rad);
            if(q.v.b<=0)return;
            if(q.p.a>0 || level>105){
                progress();
                printf("Center [%lld,%lld]\n",(long long)q.p.a,(long long)q.p.b);
                for(I v:b)printf("%.16g %.16g\n",v.a/double(U),v.b/double(U));
                throw runtime_error("unresolved center");
            }
            Box next=b;
            bool changed=false;
            for(int i=0;!mode&&i<3;i++){
                if(!b[i].width())continue;
                if(q.grad[i].a>=0){changed=true;next[i].a=b[i].b;}
                else if(q.grad[i].b<=0){changed=true;next[i].b=b[i].a;}
            }
            // Long-edge boxes may use different upper polynomials on refinement.
            // Restrict monotone coordinates to faces only for complete triangles.
            if(!mode&&changed){mono++;visit(next,level+1);return;}
            axis=estimate(rad,q.grad);
        }catch(Refine e){axis=e.axis;++coarse;}
        if(axis<0||rad[axis].width()<=1||level%17==16){
            axis=0;
            for(int i=1;i<3;i++)if(rad[i].width()>rad[axis].width())axis=i;
        }
        check(b[axis].width()>1&&level<112);
        ++split;
        Box lo=b;
        lo[axis].b=b[axis].a=b[axis].middle();
        visit(lo,level+1);visit(b,level+1);
    }
    void run(){
        const int M=8;
        auto at=[](int i){return I(i*(U/M),(i+1)*(U/M));};
        for(int i=0;i<M;i++)for(int j=mode?i:0;j<M;j++)
            for(int k=0;k<M;k++)visit({at(i),at(j),at(k)},0);
        progress();
        if(total==1)printf("Integer case %d PASS\n",mode);
        else printf("Integer case %d part %d of %d PASS across %d roots\n",mode,part,total,roots);
    }
};
}
int main(int argc,char **argv){
    try{
        check(argc==3||argc==5);
        int domain=atoi(argv[2]);check(domain==0||domain==1);
        Source input(argv[1]);Test test(input,domain);
        if(argc==5){
            test.part=atoi(argv[3]);test.total=atoi(argv[4]);
            check(test.part>=0 && test.part<test.total && test.total<=64);
        }
        test.run();
    }catch(const exception &e){fprintf(stderr,"FAIL %s\n",e.what());return 2;}
    catch(...){fprintf(stderr,"FAIL range\n");return 2;}
}
