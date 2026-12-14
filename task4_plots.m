%% task4_plots.m
clear; close all; clc;

outdir = fullfile(pwd,'images');
if ~isfolder(outdir), mkdir(outdir); end
disp(outdir)   % should end in .../lab3/images

% Vector field of the scaled system (original time)
F = @(D,x) [ (x(2)^2 - cos(x(1)))/x(2); -sin(x(1)) - D*x(2)^2 ];

%% 1. Verify equilibrium and Jacobian numerically
for D = [0 1 2*sqrt(2) 4]
    th = -atan(D);  s = (1+D^2)^(-1/4);
    res = norm(F(D,[th;s]));                    % should be ~0

    h = 1e-6; Jn = zeros(2);                    % finite-difference Jacobian
    for j = 1:2
        e = zeros(2,1); e(j) = h;
        Jn(:,j) = (F(D,[th;s]+e) - F(D,[th;s]-e))/(2*h);
    end
    Ja = [-D*s, 2; -s^2, -2*D*s];               % analytic Jacobian
    fprintf('D=%.3f  residual=%.1e  |Jn-Ja|=%.1e\n', D, res, norm(Jn-Ja));
    disp(eig(Ja).');
end

%% 2. Optional: linearised vs full nonlinear solution (D = 1)
D = 1; th = -atan(D); s = (1+D^2)^(-1/4); J = [-D*s,2; -s^2,-2*D*s];
u0 = 1e-3*[1;1];
opts = odeset('RelTol',1e-12,'AbsTol',1e-14);
[t,X] = ode45(@(t,x) F(D,x), linspace(0,10,200), [th;s]+u0, opts);
Ulin = cell2mat(arrayfun(@(tt) expm(J*tt)*u0, t, 'UniformOutput', false)').';
fprintf('max |nonlinear - linear| / |u0| = %.2e\n', ...
    max(vecnorm(X-[th s]-Ulin,2,2))/norm(u0));   % should be O(1e-3)

%% 3. Figure 2: eigenvalues vs D
Dv = linspace(0,4,401);
re = zeros(2,numel(Dv)); im = zeros(1,numel(Dv));
for k = 1:numel(Dv)
    D = Dv(k); s = (1+D^2)^(-1/4);
    ev = eig([-D*s, 2; -s^2, -2*D*s]);
    re(:,k) = sort(real(ev));
    im(k)   = max(imag(ev));
end
Dc = 2*sqrt(2);

figure('Position',[100 100 900 320]);
tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; hold on; box on;
plot(Dv,re(1,:),'b','LineWidth',1.5);
plot(Dv,re(2,:),'r--','LineWidth',1.5);
xline(Dc,':k');
xlabel('D'); ylabel('Re \lambda'); title('Real parts');
nexttile; hold on; box on;
plot(Dv,im,'b','LineWidth',1.5);
xline(Dc,':k');
xlabel('D'); ylabel('Im \lambda'); title('Imaginary part');
exportgraphics(gcf, fullfile(outdir,'task4_eigs.pdf'), 'ContentType','vector');


%% 4. Figure 1: phase portraits
Dvals = [0 0.3 2*sqrt(2) 4];
labs  = {'0','0.3','2\surd2','4'};
[TH,S] = meshgrid(linspace(-pi,pi,70), linspace(0.02,2.5,70));

figure('Position',[100 100 1300 330]);
tl = tiledlayout(1,4,'TileSpacing','compact','Padding','compact');
for i = 1:4
    D = Dvals(i);
    nexttile; hold on; box on;
    if D == 0
        C = S.^3/3 - S.*cos(TH);               % conserved quantity
        contour(TH,S,C,25,'Color',[0.7 0.7 0.7]);
    end
    % Time-rescaled field (dt = s d tau): same orbits, no singularity
    U = S.^2 - cos(TH);
    V = -S.*sin(TH) - D*S.^3;
    h = streamslice(TH,S,U,V,1.3);
    set(h,'Color',[0 0.3 0.7]);
    plot(-atan(D),(1+D^2)^(-1/4),'r.','MarkerSize',20);
    xlim([-pi pi]); ylim([0 2.5]);
    xticks([-pi 0 pi]); xticklabels({'-\pi','0','\pi'});
    xlabel('\theta'); title(['D = ' labs{i}]);
    if i == 1, ylabel('s'); end
end
exportgraphics(gcf, fullfile(outdir,'task4_portraits.pdf'), 'ContentType','vector');
