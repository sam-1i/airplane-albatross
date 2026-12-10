Dvals = [0 0.05 0.10 0.20 0.30 0.40];
theta0 = 0;
scrit = zeros(size(Dvals));

for k = 1:length(Dvals)
    D = Dvals(k);
    slo = 0.5;
    shi = 5.0;

    %binary search
    for n=1:35
        smid=(slo+shi)/2;
        if loops(D,theta0,smid)
            shi=smid;
        else
            slo=smid;
        end
    end
    scrit(k)=shi;
end

figure
plot(Dvals,scrit,'o-','LineWidth',2,...
    'MarkerSize',8)
xlabel('D')
ylabel('Minimum launch speed s_{min}')
title('Minimum speed needed to complete a loop')
grid on
box on

function tf = loops(D,theta0,s0)
f = @(t,y)[(y(2)^2-cos(y(1))) ./ y(2);-sin(y(1)) - D*y(2)^2 ];
y0 = [theta0 ; s0];
opts = odeset('RelTol',1e-8,'AbsTol',1e-8);
[t,y] = ode45(f,[0 100],y0,opts);
theta = y(:,1);
tf = max(theta) > 2*pi;
end