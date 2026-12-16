
%% PDEs Project: Kuramoto model, different grid sizes
clear; close all; clc;

% Spatial parameters
L = 2*pi;
Nv = [8,16,32];

% Time parameters
dt = 0.1;
T = 25;
Nt = round(T/dt);
time = (0:Nt)*dt;

% Store order parameter for each grid size
Rvals = zeros(Nt+1,length(Nv));

for i = 1:length(Nv)

    N = Nv(i);
    n = N^2;
    h = L/N;

    x = linspace(0,L,N+1);
    x(end) = [];
    y = linspace(0,L,N+1);
    y(end) = [];
    [X,Y] = meshgrid(x,y);

    %% Initial conditions
    rng(22);
    theta0 = 2*pi*rand(n,1);
    omega0 = randn(n,1);

    % Order parameter
    R = @(n,theta) 1/n * abs(sum(exp(1i*theta)));

    %% Coupling matrix
    sigma = 1;
    fW = @(r) exp(-r.^2/(2*sigma^2));

    coords = [X(:), Y(:)];

    dx = abs(coords(:,1) - coords(:,1).');
    dy = abs(coords(:,2) - coords(:,2).');

    dx = min(dx,L-dx);
    dy = min(dy,L-dy);

    r = sqrt(dx.^2 + dy.^2);
    W = fW(r);
    W = W ./ sum(W,2);

    %% Kuramoto equations
    a = 0.75;
    H = @(dtheta) sin(dtheta) + a*sin(2*dtheta);

    K = 1.75;
    f = @(theta,omega,W) omega + K*sum(W.*H(theta.'-theta),2);

    %% Time stepping
    thetan = theta0;

    % Initial order parameter
    Rvals(1,i) = R(n,thetan);

    for k = 1:Nt

        k1 = f(thetan,omega0,W);
        k2 = f(thetan + 0.5*dt*k1,omega0,W);
        k3 = f(thetan + 0.5*dt*k2,omega0,W);
        k4 = f(thetan + dt*k3,omega0,W);

        thetan = thetan + dt/6*(k1+2*k2+2*k3+k4);

        Rvals(k+1,i) = R(n,thetan);

    end

end

%% Plot order parameter for different grid sizes
figure;
plot(time,Rvals,'LineWidth',2.5);

xlabel('Time');
ylabel('R(t)');

legend('N = 8','N = 16','N = 32','Location','best');
ylim([0 1]);
grid on;
