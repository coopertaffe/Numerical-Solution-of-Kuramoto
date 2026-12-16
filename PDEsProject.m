%% PDEs Project solving Kuramoto model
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
K = 2.5; 
f = @(theta, omega, W) omega + K*sum(W.*H(theta.' - theta),2);

%% Time Stepping
dt = 0.1;
T = 15;
Nt = round(T/dt);
thetan = theta0;
Rvals = zeros(Nt+1,1);
time = (0:Nt)*dt;
Rvals(1) = R(n, thetan); % Order parameter at initial time
figure;
for k = 0:Nt
    k1 = f(thetan, omega0, W);
    k2 = f(thetan + 0.5*dt*k1, omega0, W);
    k3 = f(thetan + 0.5*dt*k2, omega0, W);
    k4 = f(thetan + dt*k3, omega0, W);
    thetan = thetan + dt/6*(k1 + 2*k2 + 2*k3 + k4);

    % if k==0 || mod(k,5)==0
    %    subplot(2,3,(k/5)+1);
    %    imagesc(x,y,mod(reshape(thetan,N,N),2*pi));
    %    axis square;
    %    colorbar;
    %    colormap(hsv);
    %    title(['t = ', num2str(k*dt)]);
    % end

    Rvals(k+1) = R(n, thetan); % Order parameter at time step k
end

figure;
imagesc(x,y,mod(reshape(thetan,N,N),2*pi));
axis square;
colorbar;
colormap(hsv);
title('Final Phase Distribution');

figure;
plot(time,Rvals);
xlabel('Time');
ylabel('R(t)');
title('Synchronization over time');
ylim([0 1]);
