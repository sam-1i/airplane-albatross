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

function [s,theta]=rk2(D,s0,theta0,time)
thetaprime = @(s,theta) (s^2-cos(theta))/s;
sprime= @(s,theta) -sin(theta)-D*s^2;
step=time(2)-time(1);
s=zeros(length(time),1);
s(1)=s0;
theta=zeros(length(time),1);
theta(1)=theta0;
for i=1:length(time)-1
k1s=sprime(s(i),theta(i));
k1theta=thetaprime(s(i),theta(i));
k2s=sprime(s(i)+step*k1s/2,theta(i)+step*k1theta/2);
k2theta=thetaprime(s(i)+step*k1s/2,theta(i)+step*k1theta/2);
s(i+1)=s(i)+step/2*(k1s+k2s);
theta(i+1)=theta(i)+step/2*(k1theta+k2theta);
end
end

function [s,theta]=forward_euler(D,s0,theta0,time)
thetaprime = @(s,theta) (s^2-cos(theta))/s;
sprime= @(s,theta) -sin(theta)-D*s^2;
step=time(2)-time(1);
s=zeros(length(time),1);
s(1)=s0;
theta=zeros(length(time),1);
theta(1)=theta0;
for i=1:length(time)-1
    s(i+1)=s(i)+step*sprime(s(i),theta(i));
    theta(i+1)=theta(i)+step*thetaprime(s(i),theta(i));
end
end

plot_colours={'r',[1,0.5,0],'y','g','c','b',[0.5,0,1],'m',[1,0,0.5]};
D=[0.1,1,5];
time=linspace(0,10,201);
for j=1:3
[s,theta] = runge_kutta(D(j),1,-pi/6,time);
figure(4)
hold on
plot(time,s,'color',plot_colours{j})
figure(5)
hold on
plot(time,theta,'color',plot_colours{j})
[s,theta] = rk2(D(j),1,-pi/6,time);
figure(4)
hold on
plot(time,s,'color',plot_colours{3+j})
figure(5)
hold on
plot(time,theta,'color',plot_colours{3+j})
[s,theta] = forward_euler(D(j),1,-pi/6,time);
figure(4)
hold on
plot(time,s,'color',plot_colours{6+j})
figure(5)
hold on
plot(time,theta,'color',plot_colours{6+j})
end

figure(4)
xlabel('time')
ylabel('s')
title('Solving s over time with different methods')
legend_labels = ["D=0.1 RK4","D=0.1 RK2","D=0.1 FE","D=1 RK4","D=1 RK2","D=1 FE","D=5 RK4","D=5 RK2","D=5 FE"];
legend(legend_labels, Location=("southeastoutside"));
figure(5)
xlabel('time')
ylabel('theta')
title('Solving theta over time with different methods')
legend(legend_labels, Location=("southeastoutside"));
