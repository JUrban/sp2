import numpy as np
x=np.arange(501)/500
b0,b1=np.meshgrid(x,x)
def I(b0,b1):
 z=np.clip(2*b0/(2-b1),1,1.5)
 return 2*b0*np.log(z)-(2-b1)*(z-1)
B0=b0+I(b1,b0)
B1=b1+I(b0,b1)
T=2*(b0+b1)-1
for p0 in np.arange(.775,1.001,.0125):
 X=T-B0/p0-B1/(1.55-p0)
 j=np.unravel_index(X.argmax(),X.shape)
 print(round(p0,4),b0[j],b1[j],round(X[j],6))
