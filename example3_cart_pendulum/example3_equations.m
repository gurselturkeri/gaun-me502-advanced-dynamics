function eq = example3_equations(printOut)
%EXAMPLE3_EQUATIONS  Equations of motion of Example 3 (spring cart + pendulum).
%
%   Only the dynamics: no numbers, no simulation, no plotting.
%   The simulation and animation are in example3_simulation.m.
%
%       wall --[ spring k ]-- [ cart m1 ] --> F(t)       (frictionless rail)
%                                  |
%                                  |  l   (massless rod)
%                                  |
%                                  o m2   (pendulum mass)
%
%   Generalized coordinates:  x  = cart displacement           (positive to the right)
%                             th = pendulum angle from vertical (positive to the right)
%
%   This file, in order:
%     1) Derives the equations of motion symbolically with LAGRANGE.
%     2) Derives the same equations symbolically with NEWTON (free-body diagrams).
%     3) Compares the two results term by term, shows the m2*l multiplication /
%        division between the theta equations, and checks that they are equal.
%     4) Gives the rod force T and the normal force N (only Newton gives them).
%     5) Solves each method's equations for x'' and th'' and returns them as
%        numeric functions for the simulation.
%
%   Usage:
%     example3_equations            % derive and print everything
%     eq = example3_equations(false);   % derive silently, return the results
%
%   Output structure eq:
%     EOM_newton, EOM_lagrange : symbolic equations ( ... = 0 ), [x eq.; th eq.]
%     same                     : true if the two methods give the same equations
%     T, N                     : symbolic rod force and normal force
%     acc_newton, acc_lagrange : function handles  acc(z, F, par) -> [x''; th'']
%                                z = [x; th; x'; th'],  par = [m1 m2 l k g]
%
%   Source: notes/6_Bolum 5_1 Lagrangian examples.pdf, slides 5-11
%           (1_merged.pdf pp. 204-210). In the matrix on slide 11 the sign of the
%           theta'^2 term is wrong (+ is written, the correct sign is -).

    if nargin < 1, printOut = true; end
    if printOut, pr = @fprintf; else, pr = @(varargin) []; end

    %% ============ 1) LAGRANGE DERIVATION ============
    % Symbols: X = x, TH = theta, XD = x', THD = theta', XDD = x'', THDD = theta''
    syms m1 m2 l k g F real
    % (sym instead of syms: names such as 'THD' clash with other MATLAB functions)
    X    = sym('x','real');      TH   = sym('theta','real');
    XD   = sym('xd','real');     THD  = sym('thetad','real');
    XDD  = sym('xdd','real');    THDD = sym('thetadd','real');
    q   = [X; TH];      qd  = [XD; THD];      qdd = [XDD; THDD];

    % 1a) Positions (x to the right, y up, origin at the pin when x = 0)
    r1 = [X; 0];                              % cart (pin)
    r2 = [X + l*sin(TH); -l*cos(TH)];         % pendulum bob

    % 1b) Velocities: v = (dr/dq) * q'   (chain rule)
    v1 = jacobian(r1, q) * qd;
    v2 = jacobian(r2, q) * qd;

    % 1c) Energies
    T = simplify(1/2*m1*(v1.'*v1) + 1/2*m2*(v2.'*v2));   % kinetic
    V = 1/2*k*X^2 + m2*g*l*(1 - cos(TH));                % spring + gravity
    L = T - V;

    % 1d) Generalized forces: Q_i = F . dr1/dq_i   (F acts on the cart, in x)
    Q = jacobian(r1, q).' * [F; 0];                      % = [F; 0]

    % 1e) Lagrange's equation: d/dt(dL/dq') - dL/dq = Q
    %     d/dt(f) = df/dq * q' + df/dq' * q''   (f depends on q and q')
    dLdqd = jacobian(L, qd).';
    ddt   = jacobian(dLdqd, q)*qd + jacobian(dLdqd, qd)*qdd;
    EOM_lagrange = simplify(ddt - jacobian(L, q).' - Q);  % = 0

    %% ============ 2) NEWTON DERIVATION ============
    Tc = sym('T','real');  N = sym('N','real');   % Tc: rod force (tension +), N: normal force
    a1 = [XDD; 0];
    % Acceleration of m2: a2 = a_pin + alpha x r + w x (w x r)   (rigid body, slide 13)
    rr    = [l*sin(TH); -l*cos(TH); 0];
    w     = [0; 0; THD];   alpha = [0; 0; THDD];
    a2    = [XDD; 0; 0] + cross(alpha, rr) + cross(w, cross(w, rr));
    a2    = a2(1:2);

    u = [-sin(TH); cos(TH)];      % unit vector from m2 toward the pin (along the rod)
    % Cart:     F - k x + (rod pulling the cart) + N - m1 g = m1 a1
    eqA = [F - k*X; N - m1*g] + Tc*(-u) - m1*a1;     % = 0   (A1, A2)
    % Pendulum: T (toward the pin) + weight = m2 a2
    eqB = Tc*u + [0; -m2*g] - m2*a2;                 % = 0   (B1, B2)

    % Eliminate T:
    %   x equation  = A1 + B1                         (T cancels)
    %   th equation = (B1*cos + B2*sin) / m2          (component normal to the rod, T drops out)
    %                 -> simple form:  l*th'' + x''*cos(th) + g*sin(th) = 0
    e_th = [cos(TH); sin(TH)];
    EOM_newton = simplify([ -(eqA(1) + eqB(1));
                            -(e_th.'*eqB)/m2 ]);

    %% ============ 2b) COMPARISON: NEWTON vs LAGRANGE ============
    pr('\n=== Example 3: spring cart + pendulum ===\n\n');
    pr('NEWTON   x  equation : %s = 0\n', char(collect(EOM_newton(1),   [XDD THDD])));
    pr('LAGRANGE x  equation : %s = 0\n', char(collect(EOM_lagrange(1), [XDD THDD])));
    pr('NEWTON   th equation : %s = 0\n', char(collect(EOM_newton(2),   [XDD THDD])));
    pr('LAGRANGE th equation : %s = 0\n\n', char(collect(EOM_lagrange(2), [XDD THDD])));

    names = {'x equation', 'th equation'};
    ratio = sym(zeros(2,1));
    for e = 1:2
        print_table(pr, names{e}, EOM_newton(e), EOM_lagrange(e), XDD, THDD);
        ratio(e) = simplify(EOM_lagrange(e) / EOM_newton(e));
    end
    % The equations are the same if Lagrange = (nonzero constant) * Newton
    same = isAlways(simplify(EOM_lagrange(1) - EOM_newton(1)) == 0) && ...
           isAlways(simplify(EOM_lagrange(2) - m2*l*EOM_newton(2)) == 0);
    pr('Lagrange / Newton ratio:  x: %s    th: %s\n', char(ratio(1)), char(ratio(2)));
    pr('Same as Newton?      : %s  (the th equation is only multiplied by m2*l)\n', string(same));

    % --- th equation: Newton x m2*l = Lagrange,  Lagrange / m2*l = Newton ---
    mult = m2*l;
    tN = children(expand(EOM_newton(2)));   tN = [tN{:}];   % Newton terms
    tL = children(expand(EOM_lagrange(2))); tL = [tL{:}];   % Lagrange terms
    pr('\n--- th equation: multiplying / dividing by m2*l ---\n');
    pr('Newton x m2*l, term by term:\n');
    for i = 1:numel(tN)
        pr('   m2*l * (%s)  =  %s\n', char(tN(i)), char(simplify(mult*tN(i))));
    end
    pr('   Newton x m2*l   : %s = 0\n', char(collect(expand(mult*EOM_newton(2)), [XDD THDD])));
    pr('   Lagrange        : %s = 0\n', char(collect(EOM_lagrange(2), [XDD THDD])));
    pr('   Equal?          : %s\n', string(isAlways(expand(mult*EOM_newton(2)) == expand(EOM_lagrange(2)))));
    pr('Lagrange / m2*l, term by term:\n');
    for i = 1:numel(tL)
        pr('   (%s) / (m2*l)  =  %s\n', char(tL(i)), char(simplify(tL(i)/mult)));
    end
    pr('   Lagrange / m2*l : %s = 0\n', char(collect(expand(EOM_lagrange(2)/mult), [XDD THDD])));
    pr('   Newton          : %s = 0\n', char(collect(EOM_newton(2), [XDD THDD])));
    pr('   Equal?          : %s\n', string(isAlways(expand(EOM_lagrange(2)/mult) == expand(EOM_newton(2)))));
    pr('   (m2*l ~= 0 and the right side is 0, so multiplying/dividing does not change the solution)\n\n');

    % What Newton gives in addition: T and N (once the accelerations are known)
    TN = solve([eqB.'*u == 0, eqA(2) == 0], [Tc, N]);
    pr('Rod force T          : %s\n', char(simplify(TN.T)));
    pr('Normal force N       : %s\n\n', char(simplify(TN.N)));

    %% ============ 3) ACCELERATIONS AS NUMERIC FUNCTIONS ============
    % Solve each method's two equations for x'' and th'' (separately).
    zs  = [X; TH; XD; THD];  par = [m1 m2 l k g];
    sN  = solve(EOM_newton   == 0, [XDD THDD]);
    sL  = solve(EOM_lagrange == 0, [XDD THDD]);

    eq = struct('EOM_newton',EOM_newton, 'EOM_lagrange',EOM_lagrange, 'same',same, ...
                'T',simplify(TN.T), 'N',simplify(TN.N), ...
                'acc_newton',  matlabFunction(simplify([sN.xdd; sN.thetadd]), 'Vars', {zs, F, par}), ...
                'acc_lagrange',matlabFunction(simplify([sL.xdd; sL.thetadd]), 'Vars', {zs, F, par}));
end

%% ============ LOCAL FUNCTIONS ============
function print_table(pr, name, eqN, eqL, XDD, THDD)
% Prints the terms of one equation side by side for Newton and Lagrange:
%   x'' coefficient | th'' coefficient | remaining terms | Lagrange/Newton ratio
    split = @(e) [diff(e, XDD); diff(e, THDD); simplify(subs(e, [XDD THDD], [0 0]))];
    pN = split(eqN);  pL = split(eqL);
    rows = {'x''''  coeff.', 'th'''' coeff.', 'remaining'};
    pr('--- %s ---\n', name);
    pr('%-16s | %-34s | %-40s | %s\n', 'Term', 'Newton', 'Lagrange', 'Ratio (L/N)');
    pr('%s\n', repmat('-', 1, 106));
    for i = 1:3
        if isequal(pN(i), sym(0)), r = '-'; else, r = char(simplify(pL(i)/pN(i))); end
        pr('%-16s | %-34s | %-40s | %s\n', rows{i}, char(pN(i)), char(pL(i)), r);
    end
    pr('\n');
end
