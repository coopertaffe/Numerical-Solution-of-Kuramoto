%% testing which coupling stengths converge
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
R = @(n, theta) 1/n * abs(sum(exp(1i * theta)));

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
a = 0; % amplitude values

% dtheta/dt = f
 Kv=[1.65,1.7,1.75,1.8,1.85]; % coupling strengths to test

%% Time params
dt = 0.1;
T = 100;
Nt = round(T/dt);
time = (0:Nt)*dt;
Rvals = zeros(Nt+1,length(Kv));

for i = 1:length(Kv)
    K = Kv(i);
    H = @(dtheta,a) sin(dtheta)+ a*sin(2*dtheta);
    f = @(theta, omega, W) omega + K*sum(W.*H(theta.' - theta,a),2);
    thetan = theta0;
    Rvals(1,i) = R(n, thetan); % Order parameter at initial time
for k = 1:Nt
    k1 = f(thetan, omega0, W);
    k2 = f(thetan + 0.5*dt*k1, omega0, W);
    k3 = f(thetan + 0.5*dt*k2, omega0, W);
    k4 = f(thetan + dt*k3, omega0, W);
    thetan = thetan + dt/6*(k1 + 2*k2 + 2*k3 + k4);

    Rvals(k+1,i) = R(n, thetan); % Order parameter at time step k
end
end

%% plotting 
figure;
plot(time,Rvals(:,1), 'LineWidth',2.5, 'Color', [0.4, 0.8, .933]);
hold on;
plot(time,Rvals(:,2), 'LineWidth',2.5, 'Color', [.267,.467,.667]);
plot(time,Rvals(:,3), 'LineWidth',2.5, 'Color', [.8,.733,.267]);
plot(time,Rvals(:,4), 'LineWidth',2.5, 'Color', [.133,.533,.2]);
plot(time,Rvals(:,5), 'LineWidth',2.5, 'Color', [.933,.4,.467]);
hold off
legend('K=1.65','K=1.7','K=1.75','K=1.8','K=1.85');
xlabel('Time');
ylabel('R(t)');
ylim([0 1]);