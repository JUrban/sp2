inline int iroot(Z x){
 int a=sqrt(double(x));
 while(sq(a)>x)--a;
 while(sq(a+1)<=x)++a;
 return a;
}
inline Z rawsum(Z radius2){
 Z d=L-radius2;
 int k=4+(4*d)/L,j=4+(4*d+L-1)/L;
 return min(k*L/2+Z(K)*iroot(L+d-k*L/4),L+Z(K)*iroot(L+j*d));
}
