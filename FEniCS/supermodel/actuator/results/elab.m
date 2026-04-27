z=6.0:0.05:6.2;
x=-.1:.05:.1;

%Set1
fz_z=[-0.2545873869,-0.2506603254,-0.2463745527,-0.2394033230,-0.2372623193];
fx_x=[0.0047815988,0.0023229562,0.0001729605,-0.0035160010,-0.0045374064];

%Set2

fx_x2=[0.0044316113, 0.0024944724, 0.0000338779, -0.0042221152, -0.0064842844];
fz_z2=[-0.2548561265, -0.2493054485, -0.2453080050, -0.2421725582, -0.2376607981];
cy_x2 =[-0.0000229908,  -0.0000098740, -0.0000006403, 0.0000328057, 0.0000531150];


figure
hold on
grid on
plot(x,fx_x,'r',x,fx_x2,'g')
plot(x,fx_x,'xr',x,fx_x2,'xg')
xlabel('orizontal offset (mm)')
ylabel('Fx (N)')
title('Fx vs x offset @ 6.1 mm')
legend('set1','set2')

figure
hold on
grid on
plot(z,fz_z,'r',z,fz_z2,'g')
plot(z,fz_z,'xr',z,fz_z2,'xg')
xlabel('vertical offset (mm)')
ylabel('Fz (N)')
title('Fz vs z offset')
legend('set1','set2')

figure
hold on
grid on
plot(x,cy_x2,'r')
plot(x,cy_x2,'xr')
xlabel('orizontal offset (mm)')
ylabel('Cy (N*m)')
title('Cy vs x offset @ 6.1 mm')