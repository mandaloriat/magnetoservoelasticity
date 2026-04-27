r=0.35;
j=1e6;
A=pi*r^2;
C=2*pi*r;
js=j*A/C;
mu=4*pi*1e-7;
x=-10:0.01:10;
B1=x;
B2=x;
for i=1:numel(x)
    if abs(x(i)) <= r 
        B1(i)=mu*j/2*x(i);
        B2(i)=0;
    else B1(i)=mu*j*r^2/2/x(i);
         B2(i)=mu*r*js/x(i);
    end
end
plot(x,B1,x,B2)
legend('B1','B2')