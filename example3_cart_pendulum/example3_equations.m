function eq = example3_equations(printOut)
% Equations of motion for the spring cart + pendulum (Lagrange examples, ex. 3).
% x: cart position, th: pendulum angle from vertical, both positive to the right.
%
%   example3_equations               derive and print
%   eq = example3_equations(false)   just return the results
%
% Note: slide 11 has a sign error on the theta'^2 term in the matrix form.

    if nargin < 1, printOut = true; end
    if printOut, pr = @fprintf; else, pr = @(varargin) []; end

    %% Lagrange
    syms m1 m2 l k g F real
    % sym() here because 'THD' clashes with a MATLAB function
    X    = sym('x','real');      TH   = sym('theta','real');
    XD   = sym('xd','real');     THD  = sym('thetad','real');
    XDD  = sym('xdd','real');    THDD = sym('thetadd','real');
    q   = [X; TH];      qd  = [XD; THD];      qdd = [XDD; THDD];

    r1 = [X; 0];
    r2 = [X + l*sin(TH); -l*cos(TH)];

    v1 = jacobian(r1, q) * qd;
    v2 = jacobian(r2, q) * qd;

    T = simplify(1/2*m1*(v1.'*v1) + 1/2*m2*(v2.'*v2));
    V = 1/2*k*X^2 + m2*g*l*(1 - cos(TH));
    L = T - V;

    Q = jacobian(r1, q).' * [F; 0];

    dLdqd = jacobian(L, qd).';
    ddt   = jacobian(dLdqd, q)*qd + jacobian(dLdqd, qd)*qdd;
    EOM_lagrange = simplify(ddt - jacobian(L, q).' - Q);

    %% Newton
    Tc = sym('T','real');  N = sym('N','real');   % Tc: rod tension, N: normal force
    a1 = [XDD; 0];
    % acceleration of the bob, relative to the pin
    rr    = [l*sin(TH); -l*cos(TH); 0];
    w     = [0; 0; THD];   alpha = [0; 0; THDD];
    a2    = [XDD; 0; 0] + cross(alpha, rr) + cross(w, cross(w, rr));
    a2    = a2(1:2);

    u = [-sin(TH); cos(TH)];   % along the rod, bob -> pin
    eqA = [F - k*X; N - m1*g] + Tc*(-u) - m1*a1;
    eqB = Tc*u + [0; -m2*g] - m2*a2;

    % add the x equations to cancel T; project the bob onto the tangent for theta
    e_th = [cos(TH); sin(TH)];
    EOM_newton = simplify([ -(eqA(1) + eqB(1));
                            -(e_th.'*eqB)/m2 ]);

    %% compare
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
    same = isAlways(simplify(EOM_lagrange(1) - EOM_newton(1)) == 0) && ...
           isAlways(simplify(EOM_lagrange(2) - m2*l*EOM_newton(2)) == 0);
    pr('Lagrange / Newton ratio:  x: %s    th: %s\n', char(ratio(1)), char(ratio(2)));
    pr('Same as Newton?      : %s  (the th equation is only multiplied by m2*l)\n', string(same));

    % theta equations differ only by m2*l
    mult = m2*l;
    tN = children(expand(EOM_newton(2)));   tN = [tN{:}];
    tL = children(expand(EOM_lagrange(2))); tL = [tL{:}];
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

    % T and N only come out of the Newton side
    TN = solve([eqB.'*u == 0, eqA(2) == 0], [Tc, N]);
    pr('Rod force T          : %s\n', char(simplify(TN.T)));
    pr('Normal force N       : %s\n\n', char(simplify(TN.N)));

    %% solve for the accelerations
    zs  = [X; TH; XD; THD];  par = [m1 m2 l k g];
    sN  = solve(EOM_newton   == 0, [XDD THDD]);
    sL  = solve(EOM_lagrange == 0, [XDD THDD]);

    eq = struct('EOM_newton',EOM_newton, 'EOM_lagrange',EOM_lagrange, 'same',same, ...
                'T',simplify(TN.T), 'N',simplify(TN.N), ...
                'acc_newton',  matlabFunction(simplify([sN.xdd; sN.thetadd]), 'Vars', {zs, F, par}), ...
                'acc_lagrange',matlabFunction(simplify([sL.xdd; sL.thetadd]), 'Vars', {zs, F, par}));
end

function print_table(pr, name, eqN, eqL, XDD, THDD)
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
