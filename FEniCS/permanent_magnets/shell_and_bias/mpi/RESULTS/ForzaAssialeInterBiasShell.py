import numpy as np
x=[5.2, 5.4, 5.6, 5.8, 6.0]
fzs=[0.2467, 0.2297, 0.2137, 0.1990, 0.1858]
fz1=[0.2767550007, 0.2581849806, 0.2434841476, 0.2321737634, 0.2164460931]
fz2=[0.2741006625, 0.2549537987, 0.2397299647, 0.2279765620, 0.2118992096]
fzc=np.sum([fz1,fz2],axis=0)/2
error_ax=np.sum([fzs,-fzc],axis=0)/fzs
print(error_ax*100)



y=-0.5
fz1bis=0.2159429612
fz2bis=0.2114921570
fx1=0.0226669773
fx2=0.0222190266
fxs=0.01715
rs=0.09348
fzcbis=(fz1bis+fz2bis)/2
fxc=(fx1+fx2)/2
rc=fxc/fzcbis
error_ratio=(rs-rc)/rs
print(error_ratio*100)