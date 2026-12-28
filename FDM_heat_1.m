clc; 
clear; 
close all;clf;
% FDM for 1D Heat Equation: phi_t = kappa * phi_xx
L = pi;  
T = 0.2;  
kappa = 1;

M = 20;  
N = 1000;

dx = L/M;  
dt = T/N;
r = kappa*dt/dx^2;

fprintf('r  = %.6f\n', r);

x = linspace(0, L, M+1);

% u0fun = @(x) 3*sin(2*x);
%u0fun = @(x) x.*(pi - x);
% u0fun = @(x) sin(x) + sin(2*x);
 u0fun = @(x) sin(x) + 0.5*sin(3*x);

u = zeros(M+1, N+1);
u(:,1) = u0fun(x).';          % <-- the missing line (initial condition)
u(1,:) = 0;                   % boundary conditions
u(end,:) = 0;

for n = 1:N
    for i = 2:M
        u(i,n+1) = u(i,n) + r*(u(i+1,n) - 2*u(i,n) + u(i-1,n));
    end
end

% uex = 3*exp(-4*kappa*T)*sin(2*x);
%
% uex = zeros(size(x));
% 
% for n = 1:100
%     bn = 4*(1 - (-1)^n)/(pi*n^3);
%     uex = uex + bn*exp(-kappa*n^2*T)*sin(n*x);
% end
%
% uex = exp(-kappa*T)*sin(x) + exp(-4*kappa*T)*sin(2*x);
 uex = exp(-kappa*T)*sin(x) + 0.5*exp(-9*kappa*T)*sin(3*x);

err = abs(u(:,end).' - uex);
fprintf('max(u) = %.6f\n', max(u(:,end)));
fprintf('Maximum absolute error = %.6f\n', max(err));
% Root Mean Square Error
RMSE = sqrt(mean(err.^2));
fprintf('RMSE = %.6f\n', RMSE);

figure;
plot(x, u(:,end), 'b-', 'LineWidth', 2); hold on
plot(x, uex, 'k--', 'LineWidth', 1.5); hold off
xlabel('x'); ylabel('\phi(x,\tau)');
legend('Numerical solution', 'Exact solution', 'Location', 'best');
title('1D heat equation');
grid on