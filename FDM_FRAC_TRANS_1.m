% Fractional Transport Equation (0 < alpha < 1)
% Explicit L1 Finite Difference Scheme
%
% D^alpha u + c*u_x = f(x,t)
%
% Manufactured exact solution:
% u(x,t) = u0(x)*(1+t^alpha)
%
% Boundary condition: u(0,t) = 0

clear;
clc;
close all;

% 1. Parameters
L = 1;
T = 0.5;
alpha = 0.99;
c = 1;
M = 10;
N = 1000;

dx = L/M;
dt = T/N;
x = linspace(0,L,M+1)';

g = gamma(2-alpha)*dt^alpha;
fprintf('g*c/dx = %.6f\n',g*c/dx);

% 2. Initial Conditions (Choose one case)

% Case 1: sin(pi*x)
% u0fun = @(x) sin(pi*x);
% dfun  = @(x) pi*cos(pi*x);

% Case 2: sin(x) + sin(2*x)
% u0fun = @(x) sin(x) + sin(2*x);
% dfun  = @(x) cos(x) + 2*cos(2*x);

% Case 3: x*(pi-x)
% u0fun = @(x) x.*(pi-x);
% dfun  = @(x) pi-2*x;

% Case 4: x^2*(1-x)^2
u0fun = @(x) x.^2.*(1-x).^2;
dfun  = @(x) 2*x.*(1-x).*(1-2*x);

% 3. Initialize Solution Matrix
u_frac = zeros(M+1,N+1);

% Initial condition
u_frac(:,1) = u0fun(x);

% Inflow boundary condition
u_frac(1,:) = 0;

% 4. L1 Coefficients
b = zeros(N,1);
for k = 0:N-1
    b(k+1) = (k+1)^(1-alpha) - k^(1-alpha);
end

% 5. Explicit L1 Time Stepping
% Column n   holds the solution at the previous time level
% Column n+1 holds the solution being computed (unknown)
for n = 1:N

    % Memory (history) summation.
    % The k = 1 term (b(1) = 1) is the new-minus-old difference,
    % which is already handled by the leading u_frac(:,n) below.
    % So the history sum starts at k = 2.
    sum_term = zeros(M+1,1);
    for k = 2:n
        sum_term = sum_term + ...
            b(k)*(u_frac(:,n-k+2) - u_frac(:,n-k+1));
    end

    % Upwind spatial derivative (c > 0)
    transport = zeros(M+1,1);
    transport(2:end) = ...
        (u_frac(2:end,n) - u_frac(1:end-1,n))/dx;

    % Time level
    t = n*dt;

    % Manufactured forcing function
    f = gamma(1+alpha)*u0fun(x) ...
        + c*dfun(x)*(1+t^alpha);

    % Numerical solution
    u_frac(:,n+1) = u_frac(:,n) ...
        - sum_term ...
        - g*c*transport ...
        + g*f;

    % Inflow boundary condition
    u_frac(1,n+1) = 0;
end

% 6. Exact Solution at Final Time
uex = u0fun(x)*(1+T^alpha);

% 7. Error Calculation
err = abs(u_frac(:,end) - uex);

fprintf('\nMaximum numerical solution = %.8f\n', max(u_frac(:,end)));
fprintf('Maximum exact solution     = %.8f\n', max(uex));
fprintf('Maximum absolute error     = %.8e\n', max(err));

% 8. Plot Numerical and Exact Solutions
figure;
plot(x,u_frac(:,end),'b-','LineWidth',2,'MarkerSize',5);
hold on;
plot(x,uex,'k--','LineWidth',1.8);
xlabel('x');
ylabel('\phi(x,\tau)');
legend('Numerical solution','Exact solution','Location','best');
title('Fractional Transport Equation');
grid on;
hold off;

