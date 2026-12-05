%RK4 method
function [s,theta] =  runge_kutta(D,s0,theta0,time)
thetaprime = @(s,theta) (s^2-cos(theta))/s;
sprime= @(s,theta) -sin(theta)-D*s^2;
step=time(2)-time(1);
s=zeros(length(time),1);
s(1)=s0;
theta=zeros(length(time),1);
theta(1)=theta0;
for i=1:length(time)-1
    %calculates k values for each of the equations, using the previous pair
    %of k values to work out the change in the two variables (since the
    %change is not the same for both)
    k1theta=thetaprime(s(i),theta(i));
    k1s=sprime(s(i),theta(i));
    k2theta=thetaprime(s(i)+step*k1s/2,theta(i)+step*k1theta/2);
    k2s=sprime(s(i)+step*k1s/2,theta(i)+step*k1theta/2);
    k3theta=thetaprime(s(i)+step*k2s/2,theta(i)+step*k2theta/2);
    k3s=sprime(s(i)+step*k2s/2,theta(i)+step*k2theta/2);
    k4theta=thetaprime(s(i)+step*k3s,theta(i)+step*k3theta);
    k4s=sprime(s(i)+step*k3s,theta(i)+step*k3theta);
    s(i+1)=s(i)+(step/6)*(k1s+2*k2s+2*k3s+k4s);
    theta(i+1)=theta(i)+(step/6)*(k1theta+2*k2theta+2*k3theta+k4theta);

end
end

%to plot the trajectory of the plane relative to v*
function [x,y]=trajectory(s,theta,time)
step = time(2)-time(1);
y=zeros(length(s),1);
x=zeros(length(s),1);
for i=1:length(s)-1
    y(i+1)=y(i)+step*s(i+1)*sin(theta(i+1));
    x(i+1)=x(i)+step*s(i+1)*cos(theta(i+1));

end
end

%This is where the code starts 
plot_colours={'k','r',[1,0.5,0],'y','g',[0,0.4,0.4],'c','b',[0.5,0,1],'m',[1,0,0.5]};
%The list of values of D used to create each line on the figures
D=[0,0.01,0.05,0.1,0.25,0.5,1,2,5,10,25];
for j = 1:length(D)
%The length of time to solve theta and s over, and the number of points
time=linspace(0,10,1001);
%Passes values in and solves for s and theta, using RK4
[s,theta] = runge_kutta(D(j),1,-pi/6,time);
hold on
figure(1)
plot(time, s,'color',plot_colours{j})
figure(2)  
hold on
plot(time, theta,'color',plot_colours{j})
figure(3)
[x,y]=trajectory(s,theta,time);
plot(x,y,'color',plot_colours{j})
end

figure(1)
xlabel('time')
ylabel('s')
title('Varying values of D and the effect on s over time')
lgd=legend(string(D), Location="southeastoutside");
title(lgd,'Value of D')
figure(2)
xlabel('time')
ylabel('theta')
title('Varying values of D and the effect on theta over time')
lgd=legend(string(D), Location="southeastoutside");
title(lgd,'Value of D')
figure(3)
xlabel('x/v*')
ylabel('y/v*')
title('Varying values of D and the effect on the flight path over time')
lgd=legend(string(D), Location="southeastoutside");
title(lgd,'Value of D')
