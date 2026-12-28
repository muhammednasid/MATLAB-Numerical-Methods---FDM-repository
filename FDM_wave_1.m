clc; 
clear; 
close all;
% FDM for 1D Wave Equation:  phi_tt = c^2 * phi_xx  on [0,1]
%   phi(0,t) = phi(1,t) = 0,   phi(x,0) = u0(x),   phi_t(x,0) = 0

% Parameters
L = 1;
c = 1;
T = 0.9;          % final time (the text says 0.9, so use 0.9)
M = 50;
N = 500;

% Grid sizes
dx = L/M;
dt = T/N;

% Stability parameter (CFL number), must be <= 1
r = c*dt/dx;
fprintf('r  = %.6f (must be <= 1)\n', r);

% Spatial grid
x = linspace(0, L, M+1);

% Initial condition  (change this line for the other panels)
% u0fun = @(x) sin(pi*x);
% u0fun = @(x) x.*(1 - x);
% u0fun = @(x) sin(2*pi*x);
 u0fun = @(x) sin(pi*x) + 0.5*sin(3*pi*x);

% Initialize solution matrix
u = zeros(M+1, N+1);
u(:,1) = u0fun(x).';          % level 0: initial condition
u(1,:) = 0;                   % boundary conditions
u(end,:) = 0;

% First time step (uses phi_t(x,0) = 0)
for i = 2:M
    u(i,2) = u(i,1) + 0.5*r^2*(u(i+1,1) - 2*u(i,1) + u(i-1,1));
end

% Leapfrog (central) iteration
for n = 2:N
    for i = 2:M
        u(i,n+1) = 2*u(i,n) - u(i,n-1) + r^2*(u(i+1,n) - 2*u(i,n) + u(i-1,n));
    end
end

% Exact analytical solution at final time  (change together with u0fun)
% uex = sin(pi*x)*cos(pi*c*T);
% %
% uex = zeros(size(x));
% for k = 1:2:199
%     uex = uex + (8/(pi^3*k^3)) * cos(k*pi*c*T) * sin(k*pi*x);
% end
% %
% uex = cos(2*pi*c*T)*sin(2*pi*x);
 uex = sin(pi*x)*cos(pi*c*T) + 0.5*sin(3*pi*x)*cos(3*pi*c*T);

% Calculate error
err = abs(u(:,end).' - uex);
fprintf('max|u| = %.4f\n', max(abs(u(:,end))));
fprintf('Maximum absolute error = %.8f\n', max(err));
% Root Mean Square Error
RMSE = sqrt(mean(err.^2));
fprintf('RMSE = %.6f\n', RMSE);


% Plot numerical and exact solutions
figure;
plot(x, u(:,end), 'b-', 'LineWidth', 2); 
hold on
plot(x, uex, 'k--', 'LineWidth', 1.5); 
hold off
xlabel('x'); 
ylabel('\phi(x,\tau)');
legend('Numerical solution', 'Exact solution', 'Location', 'northeast');
title('1D wave equation');
grid on;