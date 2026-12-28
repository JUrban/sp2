#include "uinterval.h"
namespace {
constexpr int NX=8;
int nearest(I t){return clamp(int(round(t.mid()*NX)),0,NX);}
I origin(int i){return I(double(i)/NX);}
struct Tensor {
    int k,d,lo,hi,r;
    vector<I> data;
    size_t index(int i,int j,int h)const{
        return ((i*(NX+1)+j)*(hi-lo+1)+h-lo)*size_t(k*k*(d+1));
    }
    Tensor(Reader &f,int k,int deg):k(k){
        Pieces p(f);
        d=p.d;lo=p.lo;hi=p.hi;r=p.r;
        need(p.m==k*k&&d==deg);
        vector<I> basis((NX+1)*k*k);
        // T_i(2x-1) in powers of x-x_0.
        for(int a=0;a<=NX;a++){
            I *v=&basis[a*k*k];
            I u=I(2)*origin(a)-I(1);
            v[0]=1;v[k]=u;v[k+1]=2;
            for(int i=2;i<k;i++)for(int l=0;l<=i;l++){
                v[i*k+l]=I(2)*u*v[(i-1)*k+l]-v[(i-2)*k+l];
                if(l)v[i*k+l]=v[i*k+l]+I(4)*v[(i-1)*k+l-1];
            }
        }
        data.resize(index(NX,NX,hi+1));
        vector<I> mid(k*k);
        for(int h=lo;h<=hi;h++)for(int q=0;q<=d;q++){
            for(int a=0;a<=NX;a++){
                auto X=&basis[a*k*k];
                for(int i=0;i<k;i++)for(int j=0;j<k;j++){
                    I v;
                    for(int l=i;l<k;l++)v=v+X[l*k+i]*p.coeff(h,l*k+j)[q];
                    mid[i*k+j]=v;
                }
                for(int b=0;b<=NX;b++){
                    auto Y=&basis[b*k*k];
                    I *out=&data[index(a,b,h)];
                    for(int i=0;i<k;i++)for(int j=0;j<k;j++){
                        I v;
                        for(int l=j;l<k;l++)v=v+Y[l*k+j]*mid[i*k+l];
                        out[(i*k+j)*(d+1)+q]=v;
                    }
                }
            }
        }
    }
    J eval(const J &x,const J &y,const J &z)const{
        int a=nearest(x.c),b=nearest(y.c),h=clamp(int(round(z.c.mid()*r)),lo,hi);
        I Z=I(h)/I(r);
        I xb=x.b-origin(a),xc=x.c-origin(a),yb=y.b-origin(b),yc=y.c-origin(b),zb=z.b-Z,zc=z.c-Z;
        const I *u=&data[index(a,b,h)];
        I B,C,dx,dy,dz;
        for(int i=k-1;i>=0;i--){
            I YB,YC,ys,zs;
            for(int j=k-1;j>=0;j--){
                auto w=u+(i*k+j)*(d+1);
                I v=w[d],c=v,g;
                for(int l=d-1;l>=0;l--){
                    g=g*zb+v;
                    v=v*zb+w[l];c=c*zc+w[l];
                }
                ys=ys*yb+YB;
                zs=zs*yb+g;
                YB=YB*yb+v;YC=YC*yc+c;
            }
            dx=dx*xb+B;
            dy=dy*xb+ys;
            dz=dz*xb+zs;
            B=B*xb+YB;C=C*xc+YC;
        }
        J out;out.b=B;out.c=C;
        for(int i=0;i<3;i++)out.d[i]=dx*x.d[i]+dy*y.d[i]+dz*z.d[i];
        return out;
    }
};
struct Correction {
    int m,l;
    I f,rho;
    Pieces D,W;
    explicit Correction(Reader &a):m(a.integer()),l(a.integer()),f(a.range()),rho(a.range()),D(a),W(a){
        need(m>=2&&l>=1&&D.m==1&&W.m==l&&f.l>0&&rho.l>0);
    }
    J eval(const J& x,const J& y,const J& t,int h)const{
        J u=vmax(0.,1.-J(f)*x),v=vmax(0.,1.-J(f)*y);
        if(u.b.h<=0||v.b.h<=0)return J(0.);
        J a=power(u,m),b=power(v,m),s=a*power(1.-x,h)+b*power(1.-y,h);
        J M=J(rho)*s*D.eval(t);
        J px=0.,py=0.,vx=1.,vy=1.,xx=2.*x-1.,yy=2.*y-1.;
        for(int i=0;i<l;i++){
            M=M+2.*(vx+vy)*W.eval(t,i);
            J ux=vx,uy=vy;
            vx=(i==0?xx:2.*xx*vx-px);
            vy=(i==0?yy:2.*yy*vy-py);
            px=ux;py=uy;
        }
        return a*b*M;
    }
};
#ifdef DIAMOND
#include "diamond.h"
#endif
struct Bound{
    int k,p,h;
    I T,eps,sigma;
    vector<Correction> caps;
    vector<Tensor> K;
    vector<Pieces> H;
    explicit Bound(Reader &a){
        k=a.integer();p=a.integer();h=a.integer();int n=a.integer();
        T=a.range();eps=a.range();sigma=a.range();
        need(2<=k&&k<=16&&1<=p&&p<=30&&1<=h&&h<=20&&0<=n&&n<=50);
        need(1<T.l&&T.h<2&&eps.l>0&&eps.h<.2&&sigma.l>0&&sigma.h<=24);
        K.emplace_back(a,k,p);K.emplace_back(a,k,p-1);
        for(int i=0;i<n;i++)caps.emplace_back(a);
        H.emplace_back(a);
        need(H[0].m==1);
        a.finish();
    }
    J kernel(const J& x,const J& y,const J &rs,const J &t)const{
        J z=square(t);
        J a=K[0].eval(x,y,z)+rs*t*K[1].eval(x,y,z);
        for(const auto &c:caps)a=a+c.eval(x,y,t,h);
        return a;
    }
    J charge(const J&r,const J&s,const J&d)const{
        J a=(r+s-2.)*J(inv(eps));
        if(a.b.l>=1)return 0.;
        J w=vmax(0.,1.-square(a));
        J g=(J(I(2.)+eps)-.5*d)*J(inv(I(1.)-square(eps)/T));
        I q=I(1)/I(15);
        J v=vmax(1.-g,.5-J(I(7)*q)*g);
        for(int n:{25,33,40,50,75,100,200,400}){
            I b=I(n)/I(100),b2=square(b);
            v=vmax(v,(J(q+b2)-g*J((I(1)-I(2)*b)*q+b2))*J(inv(square(I(1)+b))));
        }
        v=clamp1(vmax(0.,v));
        if(v.b.h<=0)return 0.;
        J F=H[0].eval(d)*expneg(J(.5)*J(sigma)*d);
        return 2.*w*v*F;
    }
    J eval(const array<J,3>& v,int domain)const{
        J u=v[0],x=v[1],y=v[2],a=J(T-I(1));
        if(domain==0){
            J i=1.-u,j=1.-u*x,l=1.-u*x*y;
            J r=1.+a*i,s=1.+a*j,d=1.+a*l;
            auto edge=[&](const J &i,const J &j,const J&r,const J&s,const J&d){
                J w=rt(r*s),t=.5*(r+s-d)*inv(w);
                J value=kernel(i,j,w,t);
#ifdef DIAMOND
                value=value+diamond(r,s,d,T);
#endif
                return value;
            };
            return edge(i,j,r,s,d)+power(y,h)*edge(i,l,r,d,s)+power(x*y,h)*edge(j,l,s,d,r);
        }
        J r=1.+a*u,s=1.+a*x,w=rt(r*s);
        J t=-1.+(1.+.5*(r+s-J(T))*inv(w))*y;
        J d=r+s-2.*w*t;
        d.b=cap(d.b,I(T.l,(I(4)*T).h));
        return kernel(u,x,w,t)+charge(r,s,d);
    }
};
using Box=array<I,3>;
struct Search{
    const Bound &test;
    int domain;
    long long n=0,signedbox=0,monotone=0,mean=0;
    int maxdepth=0;
    double start=clock()/double(CLOCKS_PER_SEC);
    void show(){
        printf("Case %d nodes %lld direct %lld centered %lld monotone %lld maxdepth %d seconds %.2f\n",domain,n,signedbox,mean,monotone,maxdepth,clock()/double(CLOCKS_PER_SEC)-start);
        fflush(stdout);
    }
    void visit(Box b,int depth=0){
        if(++n%100000==0)show();
        maxdepth=max(depth,maxdepth);
        array<J,3> v;
        for(int i=0;i<3;i++)v[i]=J(b[i],b[i].mid(),i);
        J p=test.eval(v,domain);
        need(p.ok(),"result interval");
        if(p.b.h<=0){signedbox++;return;}
        double top=p.c.h,score=-1.;
        int axis=-1;
        Box red=b;
        bool reduced=false;
        for(int i=0;i<3;i++){
            double m=b[i].mid();
            if(b[i].l>=b[i].h)continue;
            double radius=up(max(m-b[i].l,b[i].h-m));
            double gain=up(p.d[i].absmax()*radius);
            top=up(top+gain);
            double merit=gain;
            if(merit>score){axis=i;score=merit;}
            if(p.d[i].l>=0){red[i]=I(b[i].h);reduced=true;}
            else if(p.d[i].h<=0){red[i]=I(b[i].l);reduced=true;}
        }
        if(top<=0){mean++;return;}
        if(p.c.l>0 || depth>=132 || axis<0 || b[axis].mid()==b[axis].l||b[axis].mid()==b[axis].h){
            show();
            printf("Unresolved depth %d center [%g,%g] box [%g,%g]\n",depth,p.c.l,p.c.h,p.b.l,p.b.h);
            for(int i=0;i<3;i++)printf(" %.17g %.17g diff [%g, %g]\n",b[i].l,b[i].h,p.d[i].l,p.d[i].h);
            throw runtime_error("unresolved");
        }
        if(reduced){monotone++;visit(red,depth+1);return;}
        double m=b[axis].mid();
        red[axis].h=m;b[axis].l=m;
        visit(red,depth+1);visit(b,depth+1);
    }
    void run(int part,int total){
        need(total>=1&&total<=64&&0<=part&&part<total);
        constexpr int N=8;
        auto at=[](int i){return I(double(i)/N,double(i+1)/N);};
        for(int i=0;i<N;i++)for(int j=domain?i:0;j<N;j++)for(int k=0;k<N;k++)
            if(((i*N+j)*N+k)%total==part)visit({at(i),at(j),at(k)});
        show();
        need(fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW)==0,"floating point exception");
        if(total==1)printf("Certified domain %d\n",domain);
        else printf("Certified part %d of %d in domain %d\n",part,total,domain);
    }
};
}
int main(int argc,char**argv){
    try{
        need(argc==3||argc==5);
        need(fegetround()==FE_TONEAREST);
        volatile double low=numeric_limits<double>::denorm_min();
        need(low>0 && low+low==up(low),"requires gradual underflow");
        feclearexcept(FE_ALL_EXCEPT);
        Reader r(argv[1]);Bound b(r);
        int domain=atoi(argv[2]);
        need(domain==0||domain==1);
        Search test{b,domain};
        test.run(argc==5?atoi(argv[3]):0,argc==5?atoi(argv[4]):1);
    }catch(const exception &e){fprintf(stderr,"FAIL %s\n",e.what());return 1;}
}
