% Fractional Heat Equation (0 < alpha < 1) using the explicit L1 scheme
%   D^alpha u = u_xx on [0,1],  u(0,t) = u(1,t) = 0,  u(x,0) = sin(pi x)
clear;
clc;
close all;

L = 1;
T = 0.5;
alpha = 0.99;
M = 10;
N = 1000;
dx = L/M;
dt = T/N;
x = linspace(0, L, M+1);

g = gamma(2-alpha)*dt^alpha;
ratio = g/dx^2;                       % stability indicator, keep below about 0.5
fprintf('g/dx^2 = %.4f (keep below about 0.5)\n', ratio);
if ratio > 0.5
    warning('Scheme may be unstable: increase N.');
end

% Solution matrix
u_frac = zeros(M+1, N+1);

% Initial condition (zero at both ends, so it matches the boundary conditions)
% u0fun = @(x) sin(pi*x);
% u0fun = @(x) sin(pi*x) + sin(2*pi*x);
% u0fun = @(x) x.*(1 - x);
 u0fun = @(x) x.^2 .* (1 - x).^2;

u_frac(:,1) = u0fun(x)';              % <-- apply the initial condition

% Boundary conditions
u_frac(1,:) = 0;
u_frac(M+1,:) = 0;

% L1 coefficients  b(k+1) = b_k = (k+1)^(1-alpha) - k^(1-alpha)
b = zeros(N,1);
for k = 0:N-1
    b(k+1) = (k+1)^(1-alpha) - k^(1-alpha);
end

% Time stepping
for n = 1:N
    for i = 2:M
        sum_term = 0;
        for k = 1:n-1
            sum_term = sum_term + b(k+1)*(u_frac(i,n-k+1) - u_frac(i,n-k));
        end
        diffusion = (u_frac(i+1,n) - 2*u_frac(i,n) + u_frac(i-1,n))/dx^2;
        u_frac(i,n+1) = u_frac(i,n) - sum_term + g*diffusion;
    end
end


% Exact solution (matches u0fun = sin(pi x)):
% u(x,t) = sin(pi x) * E_alpha(-pi^2 t^alpha)
% uex = sin(pi*x) * mlf(alpha, -pi^2*T^alpha);
 % uex = sin(pi*x)   * mlf(alpha, pi^2,   T) + sin(2*pi*x) * mlf(alpha, 4*pi^2, T);
 % uex = zeros(size(x));
 % for k = 1:2:49                                    % odd k only
 %     uex = uex + (8/(pi^3*k^3)) * sin(k*pi*x) * mlf(alpha, (k*pi)^2, T);
 % end
 uex = zeros(size(x));
 for k = 1:2:49
     bk  = 8*(12 - pi^2*k^2) / (pi^5*k^5);          % sine coefficient of x^2(1-x)^2
     uex = uex + bk * sin(k*pi*x) * mlf(alpha, (k*pi)^2, T);
 end



err = abs(u_frac(:,end)' - uex);
fprintf('max(u) = %.5f, max(exact) = %.5f\n', max(u_frac(:,end)), max(uex));
fprintf('Maximum absolute error = %.2e\n', max(err));
% Root Mean Square Error
RMSE = sqrt(mean(err.^2));
fprintf('RMSE = %.6f\n', RMSE);



% Plot solution at final time
figure
plot(x, u_frac(:,end), 'b-', 'LineWidth', 2); hold on
plot(x, uex, 'k--', 'LineWidth', 1.5); hold off
xlabel('x')
ylabel('\phi(x,\tau)')
legend('Numerical solution', 'Exact solution', 'Location', 'south')
title('Fractional heat equation')
grid on

% ------------------------------------------------------------------

% function e = mlf(alpha, z)
% % Mittag-Leffler function E_alpha(z) by its power series (fine for |z| < about 15)
% k = 0:150;
% e = sum(z.^k ./ gamma(alpha*k + 1));
% end

%------%

 % function e = mlf(alpha, lam, tau)
 % % Mittag-Leffler value E_alpha(-lam * tau^alpha) for 0 < alpha < 1
 % t = lam^(1/alpha) * tau;
 % f = @(s) exp(-(s.^(1/alpha))*t) ./ (s.^2 + 2*s*cos(alpha*pi) + 1);
 % I = integral(f, 0, 1,   'RelTol', 1e-12, 'AbsTol', 1e-14) ...
 %     + integral(f, 1, Inf, 'RelTol', 1e-12, 'AbsTol', 1e-14);
 % e = sin(alpha*pi)/(alpha*pi) * I;
 % end

%------%

 % function e = mlf(alpha, lam, tau)
 % % Mittag-Leffler value E_alpha(-lam * tau^alpha) for 0 < alpha < 1,
 % % stable also for very large lam*tau^alpha
 % t  = lam^(1/alpha) * tau;
 % f  = @(s) exp(-(s.^(1/alpha))*t) ./ (s.^2 + 2*s*cos(alpha*pi) + 1);
 % s1 = min(1, 10*t^(-alpha));          % the integrand lives on s < about t^(-alpha)
 % I  = integral(f, 0, s1, 'RelTol', 1e-12, 'AbsTol', 1e-16);
 % if s1 < 1
 %     I = I + integral(f, s1, 1, 'RelTol', 1e-12, 'AbsTol', 1e-16);
 % end
 % I = I + integral(f, 1, Inf, 'RelTol', 1e-12, 'AbsTol', 1e-16);
 % e = sin(alpha*pi)/(alpha*pi) * I;
 % end

%-----%

 function e = mlf(alpha, lam, tau)
 % Mittag-Leffler value E_alpha(-lam * tau^alpha) for 0 < alpha < 1,
 % stable also for very large lam*tau^alpha
 t  = lam^(1/alpha) * tau;
 f  = @(s) exp(-(s.^(1/alpha))*t) ./ (s.^2 + 2*s*cos(alpha*pi) + 1);
 s1 = min(1, 10*t^(-alpha));          % the integrand lives on s < about t^(-alpha)
 I  = integral(f, 0, s1, 'RelTol', 1e-12, 'AbsTol', 1e-16);
 if s1 < 1
     I = I + integral(f, s1, 1, 'RelTol', 1e-12, 'AbsTol', 1e-16);
 end
 I = I + integral(f, 1, Inf, 'RelTol', 1e-12, 'AbsTol', 1e-16);
 e = sin(alpha*pi)/(alpha*pi) * I;
 end