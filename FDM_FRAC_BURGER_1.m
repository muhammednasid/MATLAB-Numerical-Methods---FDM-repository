 % Tempered Fractional Burgers Equation: verification by a MANUFACTURED exact solution
 %   D^{alpha,lambda} u + u u_x - nu u_xx = f(x,t),   u(0,t) = 0,  u(1,t) = exact value
 %   Exact solution  u(x,t) = u0(x) * theta(t)   (f is computed from it)
 % The unforced Burgers equation has no exact solution; this test checks the scheme.
 clear; clc; close all;
 
 % ---- choose the tempered operator --------------------------------------
 %  'thesis' : D^{alpha,lambda} u = exp(-lambda t) D^alpha( exp(lambda t) u )
 %             exact time factor  theta(t) = exp(-lambda t) (1 + t^alpha)
 %  'kernel' : (1/Gamma(1-alpha)) int exp(-lambda (t-s)) (t-s)^(-alpha) u'(s) ds
 %             exact time factor  theta(t) = 1 + t^alpha
 variant = 'thesis';
 
 % ---- choose the initial condition (1 to 4) -----------------------------
 icase = 1;
 
 L = 1;
 T = 0.3;
 alpha = 0.99;       % try 0.7, 0.9, 0.95, 0.99
 lambda = 2;
 nu = 0.1;
 M = 40;
 N = 1500;
 dx = L/M;
 dt = T/N;
 x = linspace(0, L, M+1)';

 g = gamma(2-alpha)*dt^alpha;
 fprintf('g*nu/dx^2 = %.3f (keep below about 0.5)\n', g*nu/dx^2);
 if g*nu/dx^2 > 0.5
     warning('Scheme may be unstable: increase N.');
 end
 
 % Initial condition u0, with its first and second derivatives

 % Case 1: sin(pi*x) [Default]
 % u0fun = @(x) sin(pi*x);
 % d1fun = @(x) pi*cos(pi*x);
 % d2fun = @(x) -pi^2*sin(pi*x);

 % Case 2: sin(x) + sin(2*x)
 % u0fun = @(x) sin(x) + sin(2*x);
 % d1fun = @(x) cos(x) + 2*cos(2*x);
 % d2fun = @(x) -sin(x) - 4*sin(2*x);

 % Case 3: x*(pi-x)
 % u0fun = @(x) x.*(pi-x);
 % d1fun = @(x) pi-2*x;
 % d2fun = @(x) -2+0*x;

 % Case 4: x^2*(1-x)^2
 u0fun = @(x) x.^2.*(1-x).^2;
 d1fun = @(x) 2*x.*(1-x).*(1-2*x);
 d2fun = @(x) 2*(1-6*x+6*x.^2);
 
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
 
 U0 = u0fun(x);  D1 = d1fun(x);  D2 = d2fun(x);
 u = U0 * theta(0);
 D = zeros(M+1, N);                 % column j+1 holds d_j = u^{j+1} - E*u^j
 
 for n = 0:N-1
     tnew = (n+1)*dt;
     th   = theta(tnew);
     conv = zeros(M+1, 1);
     conv(2:end) = u(2:end) .* (u(2:end) - u(1:end-1)) / dx;        % upwind u*u_x
     diff = zeros(M+1, 1);
     diff(2:M) = (u(3:M+1) - 2*u(2:M) + u(1:M-1)) / dx^2;           % central u_xx
     f = U0*Dtheta(tnew) + th^2 * (U0 .* D1) - nu*th*D2;            % manufactured forcing
     if n == 0
         mem = zeros(M+1, 1);
     else
        mem = D(:, n:-1:1) * w(1:n);                               % memory term
    end
     d = -mem - g*conv + g*nu*diff + g*f;
     D(:, n+1) = d;
     u = E*u + d;
     u(1)   = U0(1)*th;                                             % exact boundary values
     u(M+1) = U0(M+1)*th;
 end
 
 uex = U0 * theta(T);
 err = abs(u - uex);
 fprintf('max(u) = %.4f, max(exact) = %.4f\n', max(u), max(uex));
 fprintf('Maximum absolute error = %.2e\n', max(err));
 
 % Root Mean Square Error
 RMSE = sqrt(mean(err.^2));
 fprintf('RMSE = %.6f\n', RMSE);


 figure
 plot(x, u, 'b-', 'LineWidth', 2);
 hold on
 plot(x, uex, 'k--', 'LineWidth', 1.8);
 hold off

 xlabel('x')
 ylabel('\phi(x,\tau)')
 legend('Numerical solution', 'Exact solution', 'Location', 'best')
 title('Tempered Fractional Burgers')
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





