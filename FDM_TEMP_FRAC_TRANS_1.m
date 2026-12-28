% Tempered Fractional Transport Equation, initial condition sin(pi x)
% Verification by a manufactured exact solution:
%   D^{alpha,lambda} u + c u_x = f(x,t),  u(0,t) = 0,  u(x,0) = sin(pi x)
%   exact solution  u(x,t) = sin(pi x) * theta(t)
clear; clc; close all;

% ---- tempered operator: 'thesis' or 'kernel' ----------------------------
%  'thesis' : exp(-lambda t) D^alpha( exp(lambda t) u )     theta = exp(-lambda t)(1 + t^alpha)
%  'kernel' : tempered memory kernel (your earlier script)   theta = 1 + t^alpha
variant = 'thesis';

L = 1;
T = 0.5;
alpha = 0.99;        % any alpha in (0,1)
lambda = 2;
c = 1;
M = 80;
N = 1000;
dx = L/M;
dt = T/N;
x = linspace(0, L, M+1)';

g = gamma(2-alpha)*dt^alpha;
fprintf('g*c/dx = %.6f\n', g*c/dx);

% Initial condition and its derivative
u0fun = @(x) sin(pi*x);
d1fun = @(x) pi*cos(pi*x);

% Time factor theta(t) and its tempered derivative
switch variant
    case 'thesis'
        E      = exp(-lambda*dt);
        theta  = @(t) exp(-lambda*t) .* (1 + t.^alpha);
        Dtheta = @(t) exp(-lambda*t) * gamma(1 + alpha);
    case 'kernel'
        E      = 1;
        theta  = @(t) 1 + t.^alpha;
        Dtheta = @(t) gamma(1 + alpha) * kummer1F1(1 - alpha, -lambda*t);
end

% Weights  w_k = b_k * exp(-lambda*k*dt),  b_k = (k+1)^(1-alpha) - k^(1-alpha)
k = (1:N)';
w = ((k+1).^(1-alpha) - k.^(1-alpha)) .* exp(-lambda*k*dt);

U0 = u0fun(x);  D1 = d1fun(x);
u = U0 * theta(0);
D = zeros(M+1, N);                 % column j+1 holds d_j = u^{j+1} - E*u^j

for n = 0:N-1
    tnew = (n+1)*dt;
    th   = theta(tnew);
    transport = zeros(M+1, 1);
    transport(2:end) = (u(2:end) - u(1:end-1)) / dx;               % upwind, c > 0
    f = U0*Dtheta(tnew) + c*D1*th;                                 % manufactured forcing
    if n == 0
        mem = zeros(M+1, 1);
    else
        mem = D(:, n:-1:1) * w(1:n);                               % memory term
    end
    d = -mem - g*c*transport + g*f;
    D(:, n+1) = d;
    u = E*u + d;
    u(1) = 0;                                                      % inflow boundary
end

uex = U0 * theta(T);

err = abs(u - uex);
fprintf('max(u) = %.4f, max(exact) = %.6f\n', max(u), max(uex));
fprintf('Maximum absolute error = %.6e\n', max(abs(u - uex)));
% Root Mean Square Error
RMSE = sqrt(mean(err.^2));
fprintf('RMSE = %.6f\n', RMSE);


figure
plot(x, u, 'b-', 'LineWidth', 2); hold on
plot(x, uex, 'k--', 'LineWidth', 1.8); hold off
xlabel('x')
ylabel('\phi(x,\tau)')
legend('Numerical', 'Exact', 'Location', 'best')
title('Tempered fractional transport')
grid on

% ------------------------------------------------------------------
function s = kummer1F1(a, z)
% Kummer function 1F1(a; 1; z) by its power series (fine for |z| < about 10)
s = 0;
term = 1;
for k = 0:59
    s = s + term;
    term = term*(a + k)/(k + 1)^2*z;
end
end