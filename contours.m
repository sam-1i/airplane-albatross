theta=linspace(0,2*pi,1000);
s=linspace(0,3,1000);

[TH,S]=meshgrid(theta,s);
Phi=(1/3)*S.^3 - S.*cos(TH);
figure;
hold on;

%oscillation
contour(TH,S,Phi,[-0.6 -0.4 -0.2],'LineWidth',1.5,'LineColor','b');

%boundary
contour(TH,S,Phi,[0 0],'LineWidth',3,'LineColor','k');

%loop the loop
contour(TH,S,Phi,[0.2 0.6 1 2 4],'LineWidth',1.5,'LineColor','r');

%equilibrium
plot(0,1,'ko','MarkerFaceColor','k');
plot(2*pi,1,'ko','MarkerFaceColor','k');

xlabel('\theta');
ylabel('s');
title('Phase portrait for D = 0');

xlim([0 2*pi]);
ylim([0 3]);

xticks([0 pi/2 pi 3*pi/2 2*pi]);
xticklabels({'0','\pi/2','\pi','3\pi/2','2\pi'});

legend('Oscillations','Boundary','Loop the loop');
grid on;
box on;