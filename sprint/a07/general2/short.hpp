inline Z esum(int i){
    Z d=L-sq(i);
    if(d>=0){
        if(i<=3*K/5)return L+Z(K)*root(L+7*d);
        if(4*d<=L)return L+Z(K)*root(L+5*d);
        return 2*L+2*d;
    }
    Z v=L+7*d;
    int m=v>L/64?(K+root(v))/7:K/8;
    return 2*L-ce(-d*K,max(m,K/8));
}
Z strength[2*K+1];
inline Z strong(int i){return strength[i];}
inline int odd(int i,int j,Z c){
 Z S=7*L-strong(i)-strong(j);
 if(S>=2*L)return K;
 if(S==0 || c<=L)return 0;
 c=min(2*L,c);
 Z w2=2*c<=4*L-S?ce((c-L)*S,2*L-S):L-(2*L-c)*(2*L-S)/S;
 Z b=K;
 if(2*c<=4*L-S)b=ce((c-L)*K*1000,(2*L-S)*377);
 return min((int)b,rt(w2));
}
inline Z pairmax(int g,int x,int co){return sq(g)+sq(x)-fl(2*Z(g)*x*co,A);}
inline bool shortok(int g,int t,int u,int v,int e,int x){
 Z a=pairmax(g,x,u),b=pairmax(t,x,v);
 if(strong(max(g,t))+strong(x)<=5*L)return true;
 if(a<L || b<L)return false;
 return b+sq(odd(g,x,a)+e)>=2*L && a+sq(odd(t,x,b)+e)>=2*L;
}
