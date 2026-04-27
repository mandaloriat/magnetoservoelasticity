x=-.1:.05:.1;
z=.1:.05:.3;
a=[-.8,-.6,0,.6,.8];
j=0.5;
res_z=[
-0.0000337152, -0.0000399880,-1.3532053759,-0.0000003040,0.0000003719,-0.0000000000,0.0078373769;
-0.0000268367,0.0000035195,-1.3248372861,0.0000000936,0.0000002391,0.0000000000,0.0076978630;
-0.0000271247,-0.0000230835,-1.2970806498,-0.0000002236,0.0000001625,-0.0000000000,0.0075615529;
-0.0000056278,-0.0000430878,-1.2700178428,-0.0000003760,0.0000000404,0.0000000000,0.0074279999;
-0.0000247085,-0.0000160009,-1.2435499428,-0.0000001415,0.0000002701,0.0000000000,0.0072970236];


res_z(:,1:6)=res_z(:,1:6)/j;
figure(1)
grid on
hold on
title('Forces per unit of current intensity vs vertical offset')
plot(z,res_z(:,1),z,res_z(:,2),z,res_z(:,3))
legend('fx','fy','fx','flux linkage')
xlabel('z (mm)')
ylabel('Forces (N/A)')

figure(2)
grid on
hold on
title('Moments per unit of current intensity vs vertical offset')
plot(z,res_z(:,4),z,res_z(:,5),z,res_z(:,6))
legend('cx','cy','cz')
ylabel('Moments (N*m/A)')
xlabel('z (mm)')

figure(3)
title('Flux linkage vs vertical offset')
hold on
grid on
plot(z,res_z(:,7))
xlabel('z (mm)')
ylabel('Flux (V*s)')





res_x=[0.0173773190,-0.0000541380,-1.2966832164,-0.0000005232,-0.0000921370,0.0000000000,0.0075591145;
0.0086641565,-0.0000177181,-1.2969799138,-0.0000001530,-0.0000459078,-0.0000000000,0.0075610420;
-0.0000230126,-0.0000241592,-1.2970880533,-0.0000001902,0.0000002280,0.0000000000,0.0075615022;
-0.0087583784,-0.0000302092,-1.2970503111,-0.0000002108,0.0000467177,0.0000000000,0.0075604957;
-0.0174373558,-0.0000183670,-1.2966009883,-0.0000002283,0.0000926238,-0.0000000000,0.0075597372];


res_x(:,1:6)=res_x(:,1:6)/j;
figure(4)
hold on
grid on
title('Forces per unit of current intensity vs orizontal offset')
plot(x,res_x(:,1),x,res_x(:,2),x,res_x(:,3))
legend('fx','fy','fx','flux linkage')
xlabel('x (mm)')
ylabel('Forces (N/A)')

figure(5)
hold on
grid on
title('Moments per unit of current intensity vs orizontal offset')
plot(x,res_x(:,4),x,res_x(:,5),x,res_x(:,6))
legend('cx','cy','cz')
ylabel('Moments (N*m/A)')
xlabel('x (mm)')

figure(6)
title('Flux linkage vs orizontal offset')
hold on
grid on
plot(x,res_x(:,7))
xlabel('x (mm)')
ylabel('Flux (V*s)')




res_a=[0.0033986019,0.0000117575,-1.2972642699,0.0000001248,0.0000057843,0.0000000008,0.0075626693;
0.0025433550,0.0000050279,-1.2971897742,0.0000000510,0.0000043685,0.0000000003,0.0075622349;
-0.0000271247,-0.0000230835,-1.2970806498,-0.0000002236,0.0000001625,-0.0000000000,0.0075615529;
-0.0025814481,-0.0000246319,-1.2971691085,-0.0000002239,-0.0000040119,0.0000000013,0.0075621042;
-0.0034528740,-0.0000319092,-1.2972676119,-0.0000003814,-0.0000052902,0.0000000023,0.0075627604];




res_a(:,1:6)=res_a(:,1:6)/j;
figure(7)
hold on
grid on
title('Forces per unit of current intensity vs angular offset (around y axis)')
plot(a,res_a(:,1),a,res_a(:,2),a,res_a(:,3))
legend('fx','fy','fx','flux linkage')
xlabel('alpha (deg)')
ylabel('Forces (N/A)')

figure(8)
hold on
grid on
title('Moments per unit of current intensity vs angular offset (around y axis)')
plot(a,res_a(:,4),a,res_a(:,5),a,res_a(:,6))
legend('cx','cy','cz')
ylabel('Moments (N*m/A)')
xlabel('alpha (deg)')

figure(9)
title('Flux linkage vs angular offset (around y axis)')
hold on
grid on
plot(a,res_a(:,7))
xlabel('alpha (deg)')
ylabel('Flux (V*s)')