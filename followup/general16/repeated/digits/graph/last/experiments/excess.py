from math import sqrt,log2,floor
for j in range(10):
 h=28+j*.1
 c=256/h-1;t=((h*(31.96-h))**.5-2)**2
 d=h-25.6
 a=1-d/h
 base=max(4.5,h/2/d+1/a)
 fb=h*2**floor(log2(1/d))+1/a
 r=2*a-1
 print(round(h,2),*(round(z,3) for z in [base,t-c*base,fb,(fb-base)*r*r,(t-c*base)/((fb-base)*r*r)]))
