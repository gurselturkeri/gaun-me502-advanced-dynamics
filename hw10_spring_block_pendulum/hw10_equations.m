function eq = hw10_equations(doPrint)
% HW10: spring-suspended block with a pendulum.
% Derives the equations of motion symbolically with Lagrange's equation and
% checks them against Hamilton's principle (variational derivative).
%
%   hw10_equations          % print both derivations
%   eq = hw10_equations(false)

    if nargin < 1, doPrint = true; end

    syms M m l K g real
    syms y(t) theta(t)

    yd  = diff(y, t);
    thd = diff(theta, t);

    % position of m (x to the right, Y downwards)
    xm = l*sin(theta);
    Ym = y + l*cos(theta);

    T = M*yd^2/2 + m*(diff(xm,t)^2 + diff(Ym,t)^2)/2;
    V = K*y^2/2 - M*g*y - m*g*(y + l*cos(theta));
    L = simplify(T - V);

    % Hamilton's principle: delta int(L) dt = 0
    hamilton = [formula(simplify(functionalDerivative(L, y)))
                formula(simplify(functionalDerivative(L, theta)))];

    % Lagrange's equation: d/dt(dL/dqdot) - dL/dq = 0
    syms q1 q2 v1 v2 real
    Ls  = subs(L, [yd, thd], [v1, v2]);
    Ls  = subs(Ls, [y, theta], [q1, q2]);
    q   = [q1; q2];   v = [v1; v2];
    old = [q; v];     new = [y; theta; yd; thd];
    lagrange = sym(zeros(2,1));
    for i = 1:2
        dLdv = subs(diff(Ls, v(i)), old, new);
        dLdq = subs(diff(Ls, q(i)), old, new);
        lagrange(i) = simplify(diff(dLdv, t) - dLdq);
    end

    % functionalDerivative returns dL/dq - d/dt(dL/dqdot)
    same = all(isAlways(hamilton + formula(lagrange) == 0));

    eq = struct('T', T, 'V', V, 'L', L, 'lagrange', lagrange, ...
                'hamilton', hamilton, 'same', same);

    if doPrint
        fprintf('L = T - V =\n');                disp(L)
        fprintf('Lagrange, y equation:      0 =\n');  disp(lagrange(1))
        fprintf('Lagrange, theta equation:  0 =\n');  disp(lagrange(2))
        fprintf('Hamilton, delta y:         0 =\n');  disp(hamilton(1))
        fprintf('Hamilton, delta theta:     0 =\n');  disp(hamilton(2))
        fprintf('Hamilton and Lagrange give the same equations: %d\n', same);
    end
end
