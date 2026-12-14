%% Task 6: fit the model to the tracked flights
clear; close all; clc;
g = 9.81;  S = 0.0172;  rho = 1.2;  m = 0.013;   % wing area (m^2), air density, mass (kg)
c = rho*S/(2*m);                                  % C_D = k/c, C_L = l/c
if ~isfolder('images'), mkdir('images'); end
 
%% Tracked flights (x, y in metres; fps = frame rate of each clip)
flights = [ ...
 mk('Unmodified 1',30,[-0.47 -0.32 -0.10 0.09 0.29 0.45 0.63 0.81 0.97 1.14 1.28 1.45 1.61 1.77 2.00 2.15],[0.41 0.45 0.49 0.51 0.52 0.53 0.50 0.47 0.45 0.40 0.38 0.35 0.31 0.26 0.20 0.13]);
 mk('Unmodified 2',30,[-0.43 -0.24 -0.05 0.17 0.33 0.51 0.74 0.92 1.14 1.31 1.52 1.72 1.89 2.09],[0.53 0.56 0.57 0.56 0.53 0.49 0.42 0.35 0.27 0.18 0.08 -0.01 -0.11 -0.24]);
 mk('Unmodified 3',30,[-0.74 -0.53 -0.29 -0.06 0.18 0.41 0.61 0.83 1.02 1.19 1.38 1.55 1.71 1.84 1.98],[0.57 0.61 0.60 0.59 0.54 0.48 0.39 0.29 0.20 0.12 -0.02 -0.12 -0.23 -0.36 -0.47]);
 mk('Unmodified 4',30,[-0.64 -0.44 -0.22 0.01 0.22 0.47 0.68 0.86 1.06 1.25 1.46 1.65 1.82 1.99 2.17],[0.57 0.61 0.64 0.66 0.63 0.62 0.57 0.53 0.49 0.43 0.37 0.29 0.22 0.14 0.06]);
 mk('Unmodified 5',30,[-0.61 -0.41 -0.21 -0.01 0.17 0.34 0.54 0.72 0.90 1.06 1.25 1.44 1.60 1.75],[0.36 0.41 0.44 0.44 0.43 0.43 0.40 0.38 0.35 0.32 0.27 0.23 0.16 0.12]);
 mk('Safety pins 1',30,[-0.54 -0.36 -0.22 -0.04 0.10 0.23 0.32 0.40 0.46 0.51 0.53 0.56 0.56],[0.44 0.44 0.41 0.34 0.24 0.14 0.02 -0.09 -0.23 -0.37 -0.52 -0.65 -0.75]);
 mk('Safety pins 2',30,[-0.73 -0.53 -0.34 -0.13 0.07 0.24 0.38 0.55 0.68 0.81 0.93 1.03 1.13 1.22 1.28],[0.47 0.52 0.56 0.56 0.55 0.50 0.44 0.34 0.25 0.12 -0.04 -0.20 -0.39 -0.57 -0.75]);
 mk('Safety pins 3',30,[-0.57 -0.35 -0.18 -0.01 0.14 0.28 0.41 0.54 0.64 0.73 0.83 0.90 0.97 1.00],[0.62 0.66 0.67 0.62 0.57 0.50 0.42 0.30 0.18 0.03 -0.12 -0.30 -0.49 -0.66]);
 mk('Safety pins 4',30,[-0.56 -0.38 -0.20 -0.03 0.11 0.25 0.37 0.48 0.55 0.64 0.69 0.72 0.76 0.77 0.80],[0.65 0.67 0.67 0.64 0.59 0.51 0.41 0.30 0.18 0.04 -0.10 -0.23 -0.37 -0.51 -0.63]);
 mk('Safety pins 5',30,[-0.63 -0.42 -0.16 0.02 0.16 0.35 0.51 0.65 0.78 0.90 1.01 1.11 1.20 1.28 1.33 1.39],[0.56 0.61 0.62 0.61 0.57 0.52 0.41 0.32 0.20 0.10 -0.05 -0.20 -0.34 -0.51 -0.68 -0.82]);
 mk('Trailing edge 1',60,7.46-[7.46 7.25 6.94 6.63 6.32 6.08 5.76 5.47 5.20 4.89 4.65 4.36 4.07 3.81 3.50 3.24 2.97 2.75 2.49 2.20 1.88],[0.15 0.16 0.14 0.09 0.10 0.05 0.05 0.04 0.02 0.00 0.02 -0.02 -0.05 -0.05 -0.05 -0.09 -0.11 -0.17 -0.17 -0.18 -0.24]);
 mk('Trailing edge 2',60,[-4.17 -3.87 -3.62 -3.37 -3.08 -2.81 -2.64 -2.40 -2.22 -1.95 -1.71 -1.47 -1.28 -1.07 -0.86 -0.57 -0.36 -0.23 -0.08 0.13 0.34],[0.20 0.24 0.25 0.25 0.29 0.37 0.42 0.47 0.50 0.58 0.61 0.63 0.70 0.76 0.81 0.82 0.86 0.89 0.94 0.99 1.04]) ];
% the first trailing-edge flight flew towards -x, so its x is mirrored
groups = {1:5, 6:10, 11:12};
names  = {'Unmodified','Safety pins','Trailing edge down'};
 
%% Fit drag k and lift l per unit mass (shared within each configuration)
fprintf('%-20s %8s %8s %8s %8s %8s\n','configuration','k','sd(k)','C_D','C_L','rms(cm)');
for gi = 1:3
    idx = groups{gi};
    fits{gi} = fit_group(flights(idx), g);
    kf = arrayfun(@(i) getfield(fit_group(flights(i), g),'k'), idx);   % flight by flight
    fprintf('%-20s %8.4f %8.4f %8.3f %8.3f %8.2f\n', names{gi}, fits{gi}.k, std(kf), ...
        fits{gi}.k/c, fits{gi}.l/c, 100*fits{gi}.rms);
end
 
%% Drag from energy loss (independent of lift)
for gi = 1:3
    idx = groups{gi};  kE = zeros(1,numel(idx));
    for ii = 1:numel(idx)
        f = flights(idx(ii));  t = (0:numel(f.x)-1)'/f.fps;
        px = polyfit(t,f.x,3);  py = polyfit(t,f.y,3);
        tt = linspace(t(1),t(end),200);
        v = hypot(polyval(polyder(px),tt), polyval(polyder(py),tt));
        E = 0.5*v.^2 + g*polyval(py,tt);
        kE(ii) = -(E(end)-E(1))/trapz(tt,v.^3);
    end
    fprintf('%-20s k from energy = %.3f +/- %.3f\n', names{gi}, mean(kE), std(kE)/sqrt(numel(kE)));
end
 
%% Figure: tracked flights against the fitted model
figure('Position',[100 100 1300 380]);
for gi = 1:3
    subplot(1,3,gi); hold on; box on;
    idx = groups{gi};
    for ii = 1:numel(idx)
        f = flights(idx(ii));
        [xm,ym] = simulate_flight(fits{gi}.launch(ii,:), fits{gi}.k, fits{gi}.l, f, g);
        plot(f.x,f.y,'bo','MarkerSize',3)
        plot(xm,ym,'r','LineWidth',1.2)
    end
    xlabel('x (m)'); ylabel('y (m)'); axis equal; title(names{gi});
end
exportgraphics(gcf,'images/task6_fits.pdf','ContentType','vector');
 
%% ---------------- local functions ----------------
function f = mk(name,fps,x,y)
f.name = name;  f.fps = fps;  f.x = x(:);  f.y = y(:);
end
 
function dU = F_phys(U,k,l,g)        % model (3): state [theta; v; x; y]
th = U(1); v = U(2);
dU = [ l*v-g*cos(th)/v; -g*sin(th)-k*v^2; v*cos(th); v*sin(th) ];
end
 
function U = rk4_solve(F,U0,t)       % classical RK4, as in Task 5
U = zeros(numel(U0),numel(t)); U(:,1) = U0;
for i = 1:numel(t)-1
    h = t(i+1)-t(i);
    k1 = F(U(:,i)); k2 = F(U(:,i)+h*k1/2); k3 = F(U(:,i)+h*k2/2); k4 = F(U(:,i)+h*k3);
    U(:,i+1) = U(:,i) + h/6*(k1+2*k2+2*k3+k4);
end
 
end
 
function [xm,ym] = simulate_flight(q,k,l,f,g)
sub = 10;  n = numel(f.x);
t = linspace(0,(n-1)/f.fps,(n-1)*sub+1);
q(2) = max(q(2),0.5);
U = rk4_solve(@(U) F_phys(U,k,l,g),[q(1);q(2);f.x(1);f.y(1)],t);
xm = U(3,1:sub:end).';  ym = U(4,1:sub:end).';
end
 
function sse = flight_sse(q,k,l,f,g)
[xm,ym] = simulate_flight(q,k,l,f,g);
if any(~isfinite([xm;ym]))
    sse = 1e6;
else
    sse = sum((xm-f.x).^2 + (ym-f.y).^2);
end
end
 
function q0 = initial_launch(f)
n = min(5,numel(f.x));  t = (0:n-1)'/f.fps;
vx = polyfit(t,f.x(1:n),1);  vy = polyfit(t,f.y(1:n),1);
q0 = [atan2(vy(1),vx(1)), hypot(vx(1),vy(1))];
end
 
function [cost,launch] = group_cost(p,fl,g)
k = 0.1*abs(p(1));  l = 0.1*abs(p(2));
opts = optimset('Display','off','TolX',1e-5,'TolFun',1e-9,'MaxFunEvals',400);
cost = 0;  launch = zeros(numel(fl),2);
for i = 1:numel(fl)
    [q,c] = fminsearch(@(q) flight_sse(q,k,l,fl(i),g), initial_launch(fl(i)), opts);
    cost = cost + c;  launch(i,:) = q;
end
end
 
function R = fit_group(fl,g)
starts = [1 0.1; 0.2 0.5; 0.5 0.01];
opts = optimset('Display','off','TolX',1e-6,'TolFun',1e-10,'MaxFunEvals',1500,'MaxIter',400);
best.cost = inf;
for s = 1:size(starts,1)
    [p,c] = fminsearch(@(p) group_cost(p,fl,g), starts(s,:), opts);
    if c < best.cost, best.cost = c; best.p = p; end
end
[~,launch] = group_cost(best.p,fl,g);
npts = sum(arrayfun(@(f) 2*numel(f.x), fl));
R.k = 0.1*abs(best.p(1));  R.l = 0.1*abs(best.p(2));
R.launch = launch;  R.rms = sqrt(best.cost/npts);
end
