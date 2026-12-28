clc;
clear all;
% 1-D Transport Equation using FDM (upwind):  u_t + c u_x = 0
L = 1;          % Domain length
c = 1;          % Transport speed
T = 0.8;        % Final time
M = 100;        % Spatial divisions
N = 300;        % Time steps

dx = L / M;
dt = T / N;
r = c * dt / dx;

fprintf('r = %.6f\n', r);

x = linspace(0, L, M + 1)';

% u0fun = @(x) sin(pi * x); % initial condition
%u0fun = @(x) x.*(1 - x);    
% u0fun = @(x) cos(pi * x);
% u0fun = @(x) sin(2* pi * x);
 u0fun = @(x) sin(pi*x) + 0.5*sin(3*pi*x);


u = zeros(M + 1, N + 1);
u(:, 1) = u0fun(x);
u(1, :) = 0;                % inflow boundary condition

for n = 1:N
    u(1, n + 1) = 0;
    for i = 2:M + 1
        u(i, n + 1) = u(i, n) - r * (u(i, n) - u(i - 1, n));
    end
end

uex = zeros(size(x));
idx = x >= c * T;
% uex(idx) = sin(pi * (x(idx) - c * T));
%uex(idx) = (x(idx) - c*T) .* (1 - (x(idx) - c*T));
% uex(idx) = cos(pi * (x(idx) - c * T));
% uex(idx) = sin(2* pi * (x(idx) - c * T));
uex(idx) = sin(pi*(x(idx)-c*T)) + 0.5*sin(3*pi*(x(idx)-c*T));


%fprintf('max(u) = %.6f, max error = %.6f\n', max(u(:, end)), max(abs(u(:, end) - uex)));

err = abs(u(:,end) - uex);

fprintf('max(u) = %.6f\n', max(u(:,end)));
fprintf('Maximum absolute error = %.6f\n', max(err));

% Root Mean Square Error
RMSE = sqrt(mean(err.^2));
fprintf('RMSE = %.6f\n', RMSE);


plot(x, u(:, end), 'b-', 'LineWidth', 2); hold on
plot(x, uex, 'k--', 'LineWidth', 1.5); hold off
xlabel('x');
ylabel('\phi(x,\tau)');
legend('numerical', 'exact', 'Location', 'northwest');
title('1-D transport equation');
grid on
