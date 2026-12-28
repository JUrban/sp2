// Integer Bernstein test for short neighbors with a long opposite edge.
#include "uinterval.h"
namespace {
using Z=int64_t;
using Wide=__int128_t;
J operator/(const J &a,const J &b){return a*inv(b);}
using V=vector<Z>;
using Box=array<I,3>;
#ifdef DIAMOND
#include "diamond.h"
#endif
#ifdef ADAPTIVE
#if TRACE_SHARES>=2
static_assert(0<ADAPTIVE && ADAPTIVE<=25000);
#else
static_assert(0<ADAPTIVE && ADAPTIVE<=9000);
#endif
template<class X>
X adaptive(X u,X d,X e){
    X a=X(ADAPTIVE)/X(1000000),D=d*X(.5)-X(1);
#if TRACE_SHARES>=2
    X f=vmax(X(0),(X(500)*vmax(D,-D)-X(13))/X(12));
    X v=D;
#else
    X f=vmax(X(0),X(25)*vmax(D,-D)-X(.25));
    X v=vmax(D,-vmax(X(-.0625),X(3)/X(160)-D/(X(8)*a)));
#endif
    X E=a+(e-a)*(-vmax(X(-1),-f));
#ifdef TRACE_SHARES
#if TRACE_SHARES==3
    v=vmax(v,-vmax(X(-1)/X(30),-X(6)*(D+X(252)/X(10000))));
    X C=X(30);
    X K=X(ADAPTIVE<=16000?233:218)/X(10);
#else
    X C=X(TRACE_SHARES==2?3014:3006)/X(100);
    X K=X(TRACE_SHARES==2?219:247)/X(10);
#endif
    for(int j:{16,18,22,26,30}){
        X y=(X(2*j)-C+K*D/a)/X(j*j);
        v=vmax(v,-vmax(X(-.0625),-y));
    }
#endif
    for(int n=1;n<=15;n++){
        X q=X(1)/X(n+1);
        v=vmax(v,-vmax(-X(1)/X(n),-(q+q*(D-q)/e)));
    }
    for(int i:{33,40,50,60,75,100,125,150}){
        X b=X(i)/X(100);
        v=vmax(v,(X(2)*b/X(15)+D*((X(1)-X(2)*b)/X(15)+square(b)))/square(X(1)+b));
    }
    return -vmax(X(-1),-vmax(v,X(0)))*vmax(X(0),X(1)-u/E);
}
#endif
// Endpoints of the actual dyadic subdivision, enclosed separately.
struct Span{
    I l,h;
    I range()const{return I(l.l,h.h);}
};
using Intervals=array<Span,3>;
struct Clear{
    I T,eps,sigma;
    Pieces H;
    int dims[3],size;
    Z scale;
    long long n=0,signedbox=0,clipped=0,priced=0;
    int maxdepth=0;
    double start=clock()/double(CLOCKS_PER_SEC);
    explicit Clear(Reader &a):T(a.range()),eps(a.range()),sigma(a.range()),H(a){}
    void show(){
        printf("Nodes %lld direct %lld constrained %lld charged %lld maxdepth %d seconds %.2f\n",n,signedbox,clipped,priced,maxdepth,clock()/double(CLOCKS_PER_SEC)-start);
        fflush(stdout);
    }
    Z price(const Intervals &zbox) const {
        Box b;
        for(int i=0;i<3;i++)b[i]=zbox[i].range();
        I r=square(b[0]),s=square(b[1]),a=(r+s-I(2))/eps;
        if(a.l>=1)return 0;
        I d=r+s-I(2)*b[0]*b[1]*b[2];
        if(d.h<T.l)return 0;
        d.l=max(d.l,T.l);
#ifdef ADAPTIVE
        I v=adaptive(r+s-I(2),d,eps);
        a=I(0);
#else
        I g=(I(2)+eps-d*I(.5))/(I(1)-square(eps)/T);
        I q=I(1)/I(15),v=vmax(I(1)-g,I(.5)-I(7)*q*g);
        for(int i:{25,33,40,50,75,100,200,400}){
            I b=I(i)/I(100),b2=square(b);
            v=vmax(v,(q+b2-g*((I(1)-I(2)*b)*q+b2))/square(I(1)+b));
        }
#ifdef INTEGER_SHARES
        // At fixed d every alternative uses the same nonnegative taper.
        I D=d*I(.5)-I(1);
        v=vmax(v,D-I(6)*square(eps));
        for(int m=1;m<=9;++m){
            I base=I(32)*(D-eps)-I(31)/I(m+1);
            v=vmax(v,-vmax(-base,-(I(1)/I(m))));
        }
#ifdef OBTUSE_SHARES
        v=vmax(v,-vmax(-(I(8)*(D-I(eps)-square(I(eps)))),-I(1)/I(16)));
#ifdef RANK_SHARES
        v=vmax(v,-vmax(-(I(16)*D-I(119)/I(2000)),-(I(1)/I(16))));
        for(auto [n,q4]:{pair{3,12},{4,16},{4,32},{4,60},{15,3},{15,8},{15,12}}){
            I p=I(1)/I(n+1),q=I(q4)/I(4);
            auto value=p+q*(D-p)-I(n+1)*square(q*eps*I(.5));
            v=vmax(v,-vmax(-value,-(I(1)/I(n))));
        }
#endif
        int n0=0;
        for(int slope:{112,64,40,28,21,16,13,11,9,8,7,6,6,5,5}){
            ++n0;
            I p=I(1)/I(n0+1),q=I(slope);
            I value=p+q*(D-p)-I(n0+1)*square(q*I(eps)*I(.5));
            if(n0>9)value=vmax(value,I(32)*(D-I(eps))-I(31)*p);
            v=vmax(v,-vmax(-value,-(I(1)/I(n0))));
        }
#endif
#ifdef WEIGHTED_SHARES
        for(int i:{33,40,50,60,75,100,125,150}){
            I b=I(i)/I(100),b2=square(b);
            I q0=(q+b2-(I(1)-D)*((I(1)-I(2)*b)*q+b2))/square(I(1)+b);
            v=vmax(v,q0-I(1+(i>=100))*square(eps));
        }
#endif
#endif
#endif
        double t=min(1.,v.l);
        if(t<=0||a.h>=1)return 0;
        I h=H.eval(J(d)).b*expneg(sigma*d*I(.5));
        need(h.ok()&&v.ok()&&a.ok());
        I w=I(2)*I(t)*(I(1)-square(a));
        if(w.l<=0||h.h>=0)return 0;
        double z=(w*(-h)*I(double(scale))).l;
        need(isfinite(z)&&z>=0);
        return (Z)floor(min(z,double(Z(1)<<59)));
    }
    // The affine lower enclosure of the credit is a degree-one polynomial.
    // Test its coefficients in the same tensor basis as the kernel.
    bool centered(const V &f,const Intervals &zbox)const {
        J x[3];
        for(int i=0;i<3;i++){
            I center=(zbox[i].l+zbox[i].h)*I(.5);
            x[i]=J(zbox[i].range(),center,i);
        }
        J r=square(x[0]),s=square(x[1]),a=(r+s-J(2))/J(eps);
        if(a.b.l>=1)return false;
        J d=r+s-J(2)*x[0]*x[1]*x[2];
        if(d.b.h<T.l||d.b.l<1||d.b.h>5)return false;
#ifdef ADAPTIVE
        J v=adaptive(r+s-J(2),d,J(eps));
        a=J(0);
#else
        J g=(J(2)+eps-d*J(.5))/(J(1)-square(eps)/T);
        J q=J(1)/J(15),v=vmax(J(1)-g,J(.5)-J(7)*q*g);
        for(int i:{25,33,40,50,75,100,200,400}){
            J b=J(i)/J(100),b2=square(b);
            v=vmax(v,(q+b2-g*((J(1)-J(2)*b)*q+b2))/square(J(1)+b));
        }
#ifdef INTEGER_SHARES
        // At fixed d every alternative uses the same nonnegative taper.
        J D=d*J(.5)-J(1);
        v=vmax(v,D-J(6)*square(eps));
        for(int m=1;m<=9;++m){
            J base=J(32)*(D-eps)-J(31)/J(m+1);
            v=vmax(v,-vmax(-base,-(J(1)/J(m))));
        }
#ifdef OBTUSE_SHARES
        v=vmax(v,-vmax(-(J(8)*(D-J(eps)-square(J(eps)))),-J(1)/J(16)));
#ifdef RANK_SHARES
        v=vmax(v,-vmax(-(J(16)*D-J(119)/J(2000)),-(J(1)/J(16))));
        for(auto [n,q4]:{pair{3,12},{4,16},{4,32},{4,60},{15,3},{15,8},{15,12}}){
            J p=J(1)/J(n+1),q=J(q4)/J(4);
            auto value=p+q*(D-p)-J(n+1)*square(q*eps*J(.5));
            v=vmax(v,-vmax(-value,-(J(1)/J(n))));
        }
#endif
        int n0=0;
        for(int slope:{112,64,40,28,21,16,13,11,9,8,7,6,6,5,5}){
            ++n0;
            J p=J(1)/J(n0+1),q=J(slope);
            J value=p+q*(D-p)-J(n0+1)*square(q*J(eps)*J(.5));
            if(n0>9)value=vmax(value,J(32)*(D-J(eps))-J(31)*p);
            v=vmax(v,-vmax(-value,-(J(1)/J(n0))));
        }
#endif
#ifdef WEIGHTED_SHARES
        for(int i:{33,40,50,60,75,100,125,150}){
            J b=J(i)/J(100),b2=square(b);
            J q0=(q+b2-(J(1)-D)*((J(1)-J(2)*b)*q+b2))/square(J(1)+b);
            v=vmax(v,q0-J(1+(i>=100))*square(eps));
        }
#endif
#endif

#endif
        J credit=J(2)*clamp1(vmax(v,0))*vmax(1-square(a),0)
                        *vmax(-H.eval(d),0)*expneg(J(sigma)*d*J(.5));
#ifdef DIAMOND
        credit=credit-diamond(r,s,d,T);
#endif
        if(!credit.ok())return false;
        // For each coordinate use one slope and subtract a uniform error
        // from the interval variation of the derivative.
        const I scale0=I(double(scale));
        I base=credit.c*scale0;
        Z part[3][120];
        for(int j=0;j<3;j++){
            I slope(credit.d[j].mid());
            I width=(zbox[j].h-zbox[j].l)*I(.5);
            I incr=width*scale0;
            base=base-incr*I((credit.d[j]-slope).absmax());
            for(int i=0;i<dims[j];i++){
                I z=incr*slope*(I(2*i)/I(dims[j]-1)-I(1));
                if(!z.ok()||z.absmax()>=double(Z(1)<<59))return false;
                part[j][i]=Z(floor(z.l));
            }
        }
        if(!base.ok()||base.absmax()>=double(Z(1)<<59))return false;
        Z b=Z(floor(base.l));
        int pos=0;
        for(int i=0;i<dims[0];i++)for(int j=0;j<dims[1];j++){
            Z s=b+part[0][i]+part[1][j];
            for(int k=0;k<dims[2];k++)if(f[pos++]+s+part[2][k]<0)return false;
        }
        return true;
    }
    // Prove f>=0 wherever phi>=0, with lower coefficients f and upper coefficients phi.
    bool constrained(const V &f,const V &phi,Z credit) const{
        Z num=0,den=1;
        for(int i=0;i<size;i++){
            Z a=f[i]+credit;
            if(a>=0)continue;
            if(phi[i]>=0)return false;
            if(Wide(-a)*den>Wide(num)*(-phi[i])){
                num=-a;den=-phi[i];
            }
        }
        for(int i=0;i<size;i++)if(phi[i]>0 && Wide(f[i]+credit)*den<Wide(num)*phi[i])return false;
        return true;
    }
    void split(const V &a,V &l,V &u,int axis,bool ceil)const{
        int d=dims[axis],stride=1;
        for(int j=axis+1;j<3;j++)stride*=dims[j];
        V t(d*stride);
        for(int h=0;h<size;h+=d*stride){
            copy_n(a.data()+h,d*stride,t.data());
            for(int j=0;j<d;j++){
                int m=(d-1-j)*stride;
                copy_n(t.data(),stride,l.data()+h+j*stride);
                copy_n(t.data()+m,stride,u.data()+h+m);
                for(int i=0;i<m;i++)t[i]=(t[i]+t[i+stride]+Z(ceil))>>1;
            }
        }
    }
    void visit(const V &f,const V &phi,Intervals b,int depth=0){
        if(++n%100000==0)show();
        maxdepth=max(depth,maxdepth);
        Z cost=0;
#ifdef DIAMOND
        I ln=max(b[0].range().l,b[1].range().l);
        if(square(ln).l<=(I(2009)/I(2000)).h){
            I x=b[0].range(),y=b[1].range();
            I d=square(x)+square(y)-I(2)*x*y*b[2].range();
            // The opposite length is at least T on the constrained set.
            I fx=six_taper(J(square(x))).b,fy=six_taper(J(square(y))).b;
            I bound=I(double(scale))*I(2)*diamond_gamma()*knot_range(d).first*fx*fy;
            need(bound.ok()&&bound.h>=0&&bound.h<double(Z(1)<<58));
            cost=Z(ceil(bound.h));
        }
#endif
        if(*min_element(f.begin(),f.end())>=cost){signedbox++;return;}
        if(constrained(f,phi,-cost)){clipped++;return;}
        Z credit=price(b);
        if(credit&&constrained(f,phi,credit-cost)){priced++;return;}
        if(depth>=15&&centered(f,b)){priced++;return;}
        if(depth>=90){
            show();
            printf("Unresolved credit %lld\n",(long long)credit);
            for(auto x:b)printf("%.17g %.17g\n",x.l.l,x.h.h);
            throw runtime_error("unresolved");
        }
        int axis=-1;
        double score=-1;
        for(int j=2,s=1;j>=0;s*=dims[j],j--){
            int d=dims[j];
            Z diff=0;
            for(int k=0;k<size;k+=s*d)for(int l=0;l<(d-1)*s;l++){
                diff=max(diff,abs(f[k+l+s]-f[k+l]));
            }
            double v=diff*double(d);
            if(v>score){axis=j;score=v;}
        }
        if(depth%13==12)axis=(depth/13)%3;
        V a(size),c(size),p(size),q(size);
        split(f,a,c,axis,false);
        split(phi,p,q,axis,true);
        Span z=b[axis];I m=(z.l+z.h)*I(.5);
        b[axis].h=m;visit(a,p,b,depth+1);
        b[axis]=Span{m,z.h};visit(c,q,b,depth+1);
    }
    void run(Reader &a,int ncase){
        need(ncase>0&&ncase<=500);
        for(int h=0;h<ncase;h++){
            size=1;
            for(int &d:dims){d=a.integer();need(d>=2&&d<=120);size*=d;}
            int e=a.integer();need(e>=32&&e<60);scale=Z(1)<<e;
            Intervals b;
            for(Span &x:b){x.l=a.range();x.h=a.range();need(x.range().ok());}
            V f(size),phi(size);
            for(V *p:{&f,&phi}){
                need(fread(p->data(),sizeof(Z),size,a.f)==size_t(size));
                for(Z q:*p)need(q>-(Z(1)<<60)&&q<(Z(1)<<60));
            }
            visit(f,phi,b);
            printf("Long piece %d ",h);show();
        }
        a.finish();
        need(fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW)==0,"floating point exception");
        printf("Certified long-edge domain\n");
    }
};
}
int main(int argc,char**argv){
    try{
        need(argc==2);
        need(fegetround()==FE_TONEAREST);
        volatile double low=numeric_limits<double>::denorm_min();
        need(low>0 && low+low==up(low),"requires gradual underflow");
        feclearexcept(FE_ALL_EXCEPT);
        Reader a(argv[1]);int ncase=a.integer();Clear b(a);
        b.run(a,ncase);
    }catch(const exception &e){fprintf(stderr,"FAIL %s\n",e.what());return 1;}
}
