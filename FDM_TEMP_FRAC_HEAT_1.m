% Tempered Fractional Heat Equation (explicit tempered L1 scheme)
%   D^{alpha,lambda} u = u_xx on [0,1],  u(0,t) = u(1,t) = 0,  u(x,0) = sin(pi x)
clear; clc; close all;

% ---- choose the tempered operator --------------------------------------
%  'thesis' : D^{alpha,lambda} u = exp(-lambda t) D^alpha( exp(lambda t) u )   (Definition 1.4.1)
%             exact: u = exp(-lambda t) * sin(pi x) * E_alpha(-pi^2 t^alpha)
%  'kernel' : (1/Gamma(1-alpha)) int exp(-lambda (t-s)) (t-s)^(-alpha) u'(s) ds
%             (this is what your earlier script computed)
%             exact: u = sin(pi x) * T(t),  Laplace transform of T:
%                      (s+lambda)^(alpha-1) / ( s (s+lambda)^(alpha-1) + pi^2 )
variant = 'thesis';

L = 1;
T = 0.5;
alpha = 0.99;       % use N = 1000 for alpha = 0.7
lambda = 2;
M = 10;
N = 1000;
dx = L/M;
dt = T/N;
x = linspace(0, L, M+1)';

g = gamma(2-alpha)*dt^alpha;
ratio = g/dx^2;
fprintf('g/dx^2 = %.6f (keep below about 0.5)\n', ratio);
if ratio > 0.5
    warning('Scheme may be unstable: increase N.');
end

% Initial condition (anonymous function)
u0fun = @(x) sin(pi*x);

% Weights  w_k = b_k * exp(-lambda*k*dt),  b_k = (k+1)^(1-alpha) - k^(1-alpha)
k = (1:N)';
w = ((k+1).^(1-alpha) - k.^(1-alpha)) .* exp(-lambda*k*dt);
switch variant
    case 'thesis'
        E = exp(-lambda*dt);        % u^{n+1} = E*u^n - memory + g*u_xx
    case 'kernel'
        E = 1;                      % u^{n+1} = u^n - memory + g*u_xx
end

u = u0fun(x);
u(1) = 0;  u(M+1) = 0;
D = zeros(M+1, N);                  % column j+1 holds d_j = u^{j+1} - E*u^j

for n = 0:N-1
    lap = zeros(M+1, 1);
    lap(2:M) = (u(3:M+1) - 2*u(2:M) + u(1:M-1)) / dx^2;
    if n == 0
        mem = zeros(M+1, 1);
    else
        mem = D(:, n:-1:1) * w(1:n);
    end
    d = -mem + g*lap;
    D(:, n+1) = d;
    u = E*u + d;
    u(1) = 0;  u(M+1) = 0;
end

% Exact solution
switch variant
    case 'thesis'
        uex = exp(-lambda*T) * sin(pi*x) * mlf(alpha, pi^2, T);
    case 'kernel'
        uex = sin(pi*x) * kernel_mode(alpha, lambda, pi^2, T);
end

err = abs(u - uex);
fprintf('max(u) = %.5f, max(exact) = %.6f\n', max(u), max(uex));
fprintf('Maximum absolute error = %.6e\n', max(err));
% Root Mean Square Error
RMSE = sqrt(mean(err.^2));
fprintf('RMSE = %.6f\n', RMSE);


% Plot solution at final time
figure
plot(x, u, 'b-', 'LineWidth', 2); hold on
plot(x, uex, 'k--', 'LineWidth', 1.5); hold off
xlabel('x')
ylabel('\phi(x,\tau)')
legend('Numerical solution', 'Exact solution', 'Location', 'south')
title('Tempered fractional heat equation')
grid on

% ------------------------------------------------------------------
function e = mlf(alpha, lam, tau)
% Mittag-Leffler value E_alpha(-lam * tau^alpha) for 0 < alpha < 1,
% stable also for very large lam*tau^alpha
t  = lam^(1/alpha) * tau;
f  = @(s) exp(-(s.^(1/alpha))*t) ./ (s.^2 + 2*s*cos(alpha*pi) + 1);
s1 = min(1, 10*t^(-alpha));
I  = integral(f, 0, s1, 'RelTol', 1e-12, 'AbsTol', 1e-16);
if s1 < 1
    I = I + integral(f, s1, 1, 'RelTol', 1e-12, 'AbsTol', 1e-16);
end
I = I + integral(f, 1, Inf, 'RelTol', 1e-12, 'AbsTol', 1e-16);
e = sin(alpha*pi)/(alpha*pi) * I;
end

function v = kernel_mode(alpha, lambda, mu, T)
% Time factor of the mode sin(pi x) for the kernel-tempered operator, obtained by
% numerical inversion of its Laplace transform at t = T (fixed Talbot method).
F  = @(s) (s+lambda).^(alpha-1) ./ (s.*(s+lambda).^(alpha-1) + mu);
Mt = 24;
r  = 2*Mt/(5*T);
tot = 0.5*F(r)*exp(r*T);
for k = 1:Mt-1
    th  = k*pi/Mt;
    ct  = cos(th)/sin(th);
    sig = r*th*(ct + 1i);
    tau = th + (th*ct - 1)*ct;
    tot = tot + real(exp(T*sig)*F(sig)*(1 + 1i*tau));
end
v = real(r/Mt*tot);
end