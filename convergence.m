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

%% Time convergence study

dt_vals = [0.05 0.025 0.0125 0.00625];
T = 15;

% Fine reference solution
dt_ref = min(dt_vals)/8;
theta_ref = solveKuramoto(theta0,omega0,W,K,dt_ref,T);

% Calculate errors
errors = zeros(length(dt_vals),1);

for m = 1:length(dt_vals)

    dt = dt_vals(m);

    theta_num = solveKuramoto(theta0,omega0,W,K,dt,T);

    % Account for periodicity of phase
    diff = theta_num - theta_ref;
    diff = atan2(sin(diff),cos(diff));

    % Discrete RMS error
    errors(m) = sqrt(mean(diff.^2));

end

%% Plot error
figure;
loglog(dt_vals,errors,'o-','LineWidth',2.5);
hold on;

% Reference fourth-order slope
ref_line = 2*errors(end)*(dt_vals/dt_vals(end)).^4;
loglog(dt_vals,ref_line,'k--','LineWidth',1.5);

xlabel('$$\Delta t$$');
ylabel('Error');
title('RK4 Temporal Convergence');
legend('Numerical Error','Fourth-order reference','Location','northwest');
grid on;


function theta = solveKuramoto(theta0,omega,W,K,dt,T)

    n = length(theta0);
    Nt = round(T/dt);

    theta = theta0;

    f = @(theta) omega + K*sum( ...
        W.*sin(theta.'-theta),2);

    for k = 1:Nt

        k1 = f(theta);
        k2 = f(theta + 0.5*dt*k1);
        k3 = f(theta + 0.5*dt*k2);
        k4 = f(theta + dt*k3);

        theta = theta + dt/6*(k1+2*k2+2*k3+k4);

    end
end
