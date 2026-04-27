close all
clear all
clc;
A=[1,2];
B=[3,4];

figure
hold on
grid on
axis equal

range=10;%range nel quale valutare i punti del dominio esterno con rand
n=100;%numero di punti
plot([A(1),-A(1)],[A(2),A(2)]);
plot([A(1),-A(1)],[-A(2),-A(2)]);
plot([B(1),-B(1)],[B(2),B(2)]);
plot([B(1),-B(1)],[-B(2),-B(2)]);
plot([A(1),A(1)],[A(2),-A(2)]);

plot([-A(1),-A(1)],[A(2),-A(2)]);
plot([B(1),B(1)],[B(2),-B(2)]);
plot([-B(1),-B(1)],[B(2),-B(2)]);
plot([A(1),B(1)],[A(2),B(2)]);
plot([A(1),B(1)],[-A(2),-B(2)]);
plot([-A(1),-B(1)],[A(2),B(2)]);
plot([-A(1),-B(1)],[-A(2),-B(2)]);
text(A(1),A(2),' A');
text(B(1),B(2),' B');
for i=1:n
    m=[range*rand(1)-range/2,range*rand(1)-range/2];
%     m=[4,-2];
    M=shelltransf(A,B,m);
    scatter(m(1),m(2),'r');
    scatter(M(1),M(2),'g');
    text(m(1),m(2),strcat('  m',num2str(i)));
    text(M(1),M(2),strcat(' M',num2str(i)));
end