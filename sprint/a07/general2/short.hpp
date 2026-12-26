inline int odd(int i,int j,Z c){
 Z S=2*(sq(i)+sq(j))-L;
 if(j>K){Z b=8*L-7*sq(j);if(b<=L/64)return K;
  int m=(K+root(b))/7; if(m<=K/8)return K;
  S=L+2*sq(i)+ce((sq(j)-L)*K,m);}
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
 if(x>K){Z d=8*L-7*sq(x);if(d<=L/64)return true;int m=(K+root(d))/7;
    if(m<=K/8 || 2*sq(max(g,t))+ce((sq(x)-L)*K,m)>=L)return true;}
 if(a<L || b<L)return false;
 return b+sq(odd(g,x,a)+e)>=2*L && a+sq(odd(t,x,b)+e)>=2*L;
}
