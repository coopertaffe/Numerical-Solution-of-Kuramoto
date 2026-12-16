%% PDEs Project solving Kuramoto model
% videos through the timestepping
clear; close all; clc;

% spacial parameters
L = 2*pi;
N = 32;
n = N^2;
h = L/N;

x = linspace(0,L,N+1);
x(end) = []; %drop last element for periodic 
y = linspace(0,L,N+1);
y(end) = [];
[X,Y] = meshgrid(x,y);

idx = @(i,j) (j-1)*N + i;

%% initial theta and intrinsic frequencies
rng(22); % set a seed to make randomness reproducible
theta0 = 2*pi*rand(n,1); %random values between 0 and 2pi
omega0 = randn(n,1); %random with normal distribution

% order parameter
R = @(N, theta) 1/N * abs(sum(exp(1i * theta)));

%% Equations
%% W (coupling matrix?)
%gaussian kernel (higher coupling for closer oscillators)
sigma = 1;
fW = @(r) exp(-r.^2/(2*sigma^2));

% %"mexican hat" kernel (includes negative coupling for far away oscillators)
% sigma1 = .5;
% sigma2 = 1.5;
% fW = @(r) exp(-r.^2/(2*sigma1^2)) - 0.5*exp(-r.^2/(2*sigma2^2));

%distance matrix
coords = [X(:), Y(:)];

dx = abs(coords(:,1) - coords(:,1).');
dy = abs(coords(:,2) - coords(:,2).');

dx = min(dx, L-dx);
dy = min(dy, L-dy);

r = sqrt(dx.^2 + dy.^2);
W = fW(r);
W = W ./ sum(W,2); % normalize kernel

% standard sinusoidal kuramoto (a=0)
a = 0;
H = @(dtheta) sin(dtheta)+ a*sin(2*dtheta);

% dtheta/dt = f
K = 1.75; 
f = @(theta, omega, W) omega + K*sum(W.*H(theta.' - theta),2);

%% Time Stepping
dt = 0.1;
T = 100;
Nt = round(T/dt);
thetan = theta0;

Rvals = zeros(Nt+1,1);
time = (0:Nt)*dt;
Rvals(1) = R(n, thetan);

% Set up video
v = VideoWriter('Kuramoto_Evolution.mp4','MPEG-4');
v.FrameRate = 15;
open(v);

figure;
colormap(hsv);

for k = 0:Nt

    % RK4 time stepping
    k1 = f(thetan, omega0, W);
    k2 = f(thetan + 0.5*dt*k1, omega0, W);
    k3 = f(thetan + 0.5*dt*k2, omega0, W);
    k4 = f(thetan + dt*k3, omega0, W);

    thetan = thetan + dt/6*(k1 + 2*k2 + 2*k3 + k4);

    % Save order parameter
    Rvals(k+1) = R(n, thetan);

   theta_plot = reshape(thetan,N,N);

Nfine = 200;
xfine = linspace(0,L,Nfine);
yfine = linspace(0,L,Nfine);
[Xfine,Yfine] = meshgrid(xfine,yfine);

% Interpolate sine and cosine separately
sin_fine = interp2(X,Y,sin(theta_plot),Xfine,Yfine,'spline');
cos_fine = interp2(X,Y,cos(theta_plot),Xfine,Yfine,'spline');

% Reconstruct phase
theta_fine = mod(atan2(sin_fine,cos_fine),2*pi);

imagesc(xfine,yfine,theta_fine);
axis square;
set(gca,'YDir','normal');
colorbar;
colormap(hsv);
clim([0 2*pi]);

    drawnow;

    % Capture frame
    frame = getframe(gcf);
    writeVideo(v,frame);

end

% Close video
close(v);

%% Final phase distribution
figure;
imagesc(x,y,mod(reshape(thetan,N,N),2*pi));
axis square;
colorbar;
colormap(hsv);
clim([0 2*pi]);
title('Final Phase Distribution');

%% Synchronization over time
figure;
plot(time,Rvals);
xlabel('Time');
ylabel('R(t)');
title('Synchronization over time');
ylim([0 1]);