% LQR control of the spring cart + pendulum.
% Designed on the linearized model, tested on the nonlinear one.
clear; clc; close all

m1 = 2; m2 = 1; l = 0.5; k = 40; g = 9.81;

x_ref = 0.5;         % m
th0   = 25*pi/180;   % rad
tEnd  = 8;
tspan = linspace(0, tEnd, 801);

% state: z = [x; v; th; w]
A = [0        1  0                    0;
     -k/m1    0  m2*g/m1              0;
     0        0  0                    1;
     k/(m1*l) 0  -(m1+m2)*g/(m1*l)    0];
B = [0; 1/m1; 0; -1/(m1*l)];

Q = diag([100 1 50 1]);
R = 0.1;
K = lqr(A, B, Q, R);

fprintf('K = [%s]\n', num2str(K, '%8.2f'));
fprintf('closed-loop poles:\n'); disp(eig(A - B*K));

zr = [x_ref; 0; 0; 0];
ctrl = @(z) -K*(z - zr) + k*x_ref;   % k*x_ref holds the cart against the spring

z0 = [0; 0; th0; 0];
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
[t, z]   = ode45(@(t,z) cartpend(z, ctrl(z), m1, m2, l, k, g), tspan, z0, opts);
[t0, z0] = ode45(@(t,z) cartpend(z, 0,       m1, m2, l, k, g), tspan, z0, opts);

F = zeros(size(t));
for i = 1:numel(t), F(i) = ctrl(z(i,:).'); end

% chamfer joins: thick lines otherwise break up on some OpenGL drivers
figure('Color', 'w', 'Position', [100 100 800 700], 'DefaultLineLineJoin', 'chamfer');

subplot(3,1,1)
plot(t, z(:,1), 'LineWidth', 1.5); hold on
plot(t0, z0(:,1), '--', 'Color', [.6 .6 .6])
yline(x_ref, 'k:');
ylabel('x [m]'); grid on
legend('LQR', 'no control', 'x_{ref}', 'Location', 'best')
title('LQR control of the cart + pendulum')

subplot(3,1,2)
plot(t, z(:,3)*180/pi, 'LineWidth', 1.5); hold on
plot(t0, z0(:,3)*180/pi, '--', 'Color', [.6 .6 .6])
ylabel('\theta [deg]'); grid on

subplot(3,1,3)
plot(t, F, 'LineWidth', 1.5)
ylabel('F [N]'); xlabel('t [s]'); grid on


function dz = cartpend(z, F, m1, m2, l, k, g)
    x = z(1); v = z(2); th = z(3); w = z(4);
    s = sin(th); c = cos(th);
    d = m1 + m2*s^2;
    dv = (-k*x + m2*l*w^2*s + m2*g*s*c + F) / d;
    dw = (k*x*c - m2*l*w^2*s*c - (m1+m2)*g*s - F*c) / (l*d);
    dz = [v; dv; w; dw];
end
