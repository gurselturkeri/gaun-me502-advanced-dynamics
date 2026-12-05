function result = example3_cart_pendulum(varargin)
%EXAMPLE3_CART_PENDULUM  ME502 "Lagrangian examples" Example 3: spring cart + pendulum.
%
%   System (slides 5-11):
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
%     4) Solves the equations with ode45.
%     5) Computes the rod force T and the normal force N (given only by Newton).
%     6) Animates the system (optionally saves a video).
%
%   Usage:
%     example3_cart_pendulum                       % run with default values
%     example3_cart_pendulum('F0',0,'th0',60)      % no force, release from 60 degrees
%     example3_cart_pendulum('m1',5,'k',100)       % change mass and spring stiffness
%     example3_cart_pendulum('speed',0.5)          % play at half speed
%     example3_cart_pendulum('save',true)          % save example3_cart_pendulum.avi
%       (record the video in MATLAB with a display; in 'matlab -batch' mode
%        some frames can show broken, dashed-looking lines)
%     r = example3_cart_pendulum('show',false);    % compute only, return results
%
%   Source: notes/6_Bolum 5_1 Lagrangian examples.pdf, slides 5-11
%           (1_merged.pdf pp. 204-210). In the matrix on slide 11 the sign of the
%           theta'^2 term is wrong (+ is written, the correct sign is -); the
%           correct form is used below.

    %% ============ 0) PARAMETERS ============
    p = inputParser;
    p.addParameter('m1', 2);        % cart mass                  [kg]
    p.addParameter('m2', 1);        % pendulum mass              [kg]
    p.addParameter('l', 0.5);       % rod length                 [m]
    p.addParameter('k', 40);        % spring stiffness           [N/m]
    p.addParameter('g', 9.81);      % gravitational acceleration [m/s^2]
    p.addParameter('F0', 5);        % force amplitude            [N]
    p.addParameter('w', 4);         % force frequency            [rad/s]   F = F0*sin(w*t)
    p.addParameter('x0', 0);        % initial cart position      [m]
    p.addParameter('th0', 25);      % initial pendulum angle     [deg]
    p.addParameter('tEnd', 12);     % simulation time            [s]
    p.addParameter('fps', 30);      % animation frame rate       [frames/s]
    p.addParameter('speed', 1);     % playback speed factor
    p.addParameter('show', true);   % show the animation
    p.addParameter('save', false);  % save the animation as a video
    p.addParameter('file', 'example3_cart_pendulum.avi');
    p.parse(varargin{:});
    o = p.Results;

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
    fprintf('\n=== Example 3: spring cart + pendulum ===\n\n');
    fprintf('NEWTON   x  equation : %s = 0\n', char(collect(EOM_newton(1),   [XDD THDD])));
    fprintf('LAGRANGE x  equation : %s = 0\n', char(collect(EOM_lagrange(1), [XDD THDD])));
    fprintf('NEWTON   th equation : %s = 0\n', char(collect(EOM_newton(2),   [XDD THDD])));
    fprintf('LAGRANGE th equation : %s = 0\n\n', char(collect(EOM_lagrange(2), [XDD THDD])));

    names = {'x equation', 'th equation'};
    ratio = sym(zeros(2,1));
    for e = 1:2
        print_table(names{e}, EOM_newton(e), EOM_lagrange(e), XDD, THDD);
        ratio(e) = simplify(EOM_lagrange(e) / EOM_newton(e));
    end
    % The equations are the same if Lagrange = (nonzero constant) * Newton
    same = isAlways(simplify(EOM_lagrange(1) - EOM_newton(1)) == 0) && ...
           isAlways(simplify(EOM_lagrange(2) - m2*l*EOM_newton(2)) == 0);
    fprintf('Lagrange / Newton ratio:  x: %s    th: %s\n', char(ratio(1)), char(ratio(2)));
    fprintf('Same as Newton?      : %s  (the th equation is only multiplied by m2*l)\n', string(same));

    % --- th equation: Newton x m2*l = Lagrange,  Lagrange / m2*l = Newton ---
    mult = m2*l;
    tN = children(expand(EOM_newton(2)));   tN = [tN{:}];   % Newton terms
    tL = children(expand(EOM_lagrange(2))); tL = [tL{:}];   % Lagrange terms
    fprintf('\n--- th equation: multiplying / dividing by m2*l ---\n');
    fprintf('Newton x m2*l, term by term:\n');
    for i = 1:numel(tN)
        fprintf('   m2*l * (%s)  =  %s\n', char(tN(i)), char(simplify(mult*tN(i))));
    end
    fprintf('   Newton x m2*l   : %s = 0\n', char(collect(expand(mult*EOM_newton(2)), [XDD THDD])));
    fprintf('   Lagrange        : %s = 0\n', char(collect(EOM_lagrange(2), [XDD THDD])));
    fprintf('   Equal?          : %s\n', string(isAlways(expand(mult*EOM_newton(2)) == expand(EOM_lagrange(2)))));
    fprintf('Lagrange / m2*l, term by term:\n');
    for i = 1:numel(tL)
        fprintf('   (%s) / (m2*l)  =  %s\n', char(tL(i)), char(simplify(tL(i)/mult)));
    end
    fprintf('   Lagrange / m2*l : %s = 0\n', char(collect(expand(EOM_lagrange(2)/mult), [XDD THDD])));
    fprintf('   Newton          : %s = 0\n', char(collect(EOM_newton(2), [XDD THDD])));
    fprintf('   Equal?          : %s\n', string(isAlways(expand(EOM_lagrange(2)/mult) == expand(EOM_newton(2)))));
    fprintf('   (m2*l ~= 0 and the right side is 0, so multiplying/dividing does not change the solution)\n\n');

    % What Newton gives in addition: T and N (once the accelerations are known)
    TN = solve([eqB.'*u == 0, eqA(2) == 0], [Tc, N]);
    fprintf('Rod force T          : %s\n', char(simplify(TN.T)));
    fprintf('Normal force N       : %s\n\n', char(simplify(TN.N)));

    %% ============ 3) NUMERICAL SOLUTION ============
    % Form M(q) q'' = h(q, q', t) (written by hand, same as the equations above):
    %   [m1+m2       m2 l cos th] [x'' ]   [F - k x + m2 l th'^2 sin th]
    %   [m2 l cos th m2 l^2     ] [th''] = [-m2 g l sin th            ]
    Fun  = @(t) o.F0*sin(o.w*t);
    opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
    z0   = [o.x0; o.th0*pi/180; 0; 0];                    % [x; th; x'; th']
    [t, z] = ode45(@(t,z) rhs(t,z,o,Fun), [0 o.tEnd], z0, opts);

    % Accelerations, T and N at every time step
    n = numel(t);  acc = zeros(n,2);
    for i = 1:n
        d = rhs(t(i), z(i,:).', o, Fun);  acc(i,:) = d(3:4).';
    end
    x = z(:,1); th = z(:,2); thd = z(:,4); xdd = acc(:,1);
    Trod  = o.m2*(o.g*cos(th) + o.l*thd.^2 - xdd.*sin(th));
    Nnorm = o.m1*o.g + Trod.*cos(th);

    result = struct('t',t,'x',x,'th',th,'xd',z(:,3),'thd',thd, ...
                    'T',Trod,'N',Nnorm,'EOM',EOM_lagrange,'same_as_newton',same);

    if ~o.show && ~o.save, return; end

    %% ============ 4) ANIMATION ============
    fig = figure('Name','Example 3: spring cart + pendulum','Color','w', ...
                 'Position',[80 80 1000 700],'Visible',matlab.lang.OnOffSwitchState(o.show));

    % --- Top panel: mechanism ---
    ax1 = subplot(3,1,[1 2]); hold(ax1,'on'); axis(ax1,'equal'); axis(ax1,'off');
    wall = -0.9;  xmax = max(abs(x)) + o.l + 0.3;
    xlim(ax1,[wall-0.05, xmax]);  ylim(ax1,[-o.l-0.25, 0.35]);
    cw = 0.30; ch = 0.14; yr = 0;                   % cart width, cart height, rail height
    plot(ax1,[wall wall],[-0.02 0.3],'k','LineWidth',4);             % wall
    plot(ax1,[wall xmax],[yr yr],'k','LineWidth',1.5);                % rail
    plot(ax1,[wall xmax],[yr yr]-0.02,'k','LineWidth',1.5);
    plot(ax1,[0 0],[yr-0.06 yr-0.03],'Color',[.5 .5 .5]);             % x = 0 mark
    text(ax1,0.02,yr-0.06,'x = 0','HorizontalAlignment','left','Color',[.5 .5 .5]);

    hSpring = plot(ax1,nan,nan,'k','LineWidth',1.5);
    hCart   = patch(ax1,nan,nan,[0.85 0.1 0.2],'EdgeColor','k','LineWidth',1.5);
    hWheel1 = plot(ax1,nan,nan,'o','MarkerSize',8,'MarkerFaceColor',[.4 .4 .4],'MarkerEdgeColor','k');
    hWheel2 = plot(ax1,nan,nan,'o','MarkerSize',8,'MarkerFaceColor',[.4 .4 .4],'MarkerEdgeColor','k');
    hVert   = plot(ax1,nan,nan,':','Color',[.5 .5 .5]);
    hRod    = plot(ax1,nan,nan,'k','LineWidth',3);
    hTrace  = plot(ax1,nan,nan,'-','Color',[0.2 0.4 0.9 0.35],'LineWidth',1);
    hBob    = plot(ax1,nan,nan,'o','MarkerSize',18,'MarkerFaceColor','k','MarkerEdgeColor','k');
    hPin    = plot(ax1,nan,nan,'o','MarkerSize',6,'MarkerFaceColor','w','MarkerEdgeColor','k');
    hF      = quiver(ax1,0,0,0,0,0,'Color',[0.85 0.1 0.2],'LineWidth',2.5,'MaxHeadSize',0.8);
    hT      = quiver(ax1,0,0,0,0,0,'Color',[0.1 0.35 0.8],'LineWidth',2.5,'MaxHeadSize',0.8);
    hFtxt   = text(ax1,0,0,'F','Color',[0.85 0.1 0.2],'FontWeight','bold');
    hTtxt   = text(ax1,0,0,'T','Color',[0.1 0.35 0.8],'FontWeight','bold');
    hInfo   = text(ax1,wall+0.05,0.30,'','FontName','monospaced','FontSize',11);
    title(ax1,'Example 3: spring cart + pendulum  (Lagrange = Newton)');

    % --- Bottom panel: x(t) and theta(t) ---
    ax2 = subplot(3,1,3); hold(ax2,'on'); grid(ax2,'on');
    yyaxis(ax2,'left');  hx  = plot(ax2,nan,nan,'LineWidth',1.6); ylabel(ax2,'x  [m]');
    ylim(ax2,[-1 1]*max(1e-3,1.1*max(abs(x))));
    yyaxis(ax2,'right'); hth = plot(ax2,nan,nan,'LineWidth',1.6); ylabel(ax2,'\theta  [deg]');
    ylim(ax2,[-1 1]*max(1,1.1*max(abs(th))*180/pi));
    xlim(ax2,[0 o.tEnd]); xlabel(ax2,'t  [s]');
    legend(ax2,{'x(t)','\theta(t)'},'Location','northeast');

    % Equally spaced frames
    tk = (0:1/o.fps:o.tEnd).';
    zk = interp1(t, [x th Trod Nnorm], tk);
    scaleF = 0.03;  scaleT = 0.012;                 % arrow lengths [m/N]

    if o.save
        vw = VideoWriter(o.file, 'Motion JPEG AVI');
        vw.FrameRate = o.fps;  open(vw);
    end
    traceX = nan(numel(tk),1); traceY = traceX;
    for i = 1:numel(tk)
        if ~isvalid(fig), break; end
        xi = zk(i,1); thi = zk(i,2); Ti = zk(i,3); Ni = zk(i,4); Fi = Fun(tk(i));
        px = xi;  py = yr + ch/2 + 0.02;            % pin (middle of the cart)
        bx = px + o.l*sin(thi);  by = py - o.l*cos(thi);

        [sx, sy] = spring_xy(wall, px - cw/2, py, 10, 0.03);
        set(hSpring,'XData',sx,'YData',sy);
        set(hCart,'XData',px + cw/2*[-1 1 1 -1],'YData',yr + 0.03 + [0 0 ch ch]);
        set(hWheel1,'XData',px - cw/3,'YData',yr + 0.02);
        set(hWheel2,'XData',px + cw/3,'YData',yr + 0.02);
        set(hVert,'XData',[px px],'YData',[py py - o.l - 0.05]);
        set(hRod,'XData',[px bx],'YData',[py by]);
        set(hBob,'XData',bx,'YData',by);
        set(hPin,'XData',px,'YData',py);
        traceX(i) = bx; traceY(i) = by;
        set(hTrace,'XData',traceX(max(1,i-60):i),'YData',traceY(max(1,i-60):i));

        % F arrow: from the right face of the cart (F > 0) or the left face (F < 0)
        fx0 = px + sign(Fi + eps)*cw/2;
        set(hF,'XData',fx0,'YData',py,'UData',Fi*scaleF,'VData',0);
        set(hFtxt,'Position',[fx0 + Fi*scaleF/2, py + 0.05]);
        % T arrow: on m2, toward the pin
        ux = -sin(thi); uy = cos(thi);
        set(hT,'XData',bx,'YData',by,'UData',Ti*scaleT*ux,'VData',Ti*scaleT*uy);
        set(hTtxt,'Position',[bx + Ti*scaleT*ux - 0.05, by + Ti*scaleT*uy]);

        set(hInfo,'String',sprintf('t = %5.2f s   x = %+6.3f m   \\theta = %+6.1f°   T = %5.1f N   N = %5.1f N', ...
            tk(i), xi, thi*180/pi, Ti, Ni));
        set(hx,'XData',tk(1:i),'YData',zk(1:i,1));
        set(hth,'XData',tk(1:i),'YData',zk(1:i,2)*180/pi);

        if o.save
            writeVideo(vw, getframe(fig));
        else
            drawnow;  pause(1/(o.fps*o.speed));
        end
    end
    if o.save
        close(vw);  fprintf('Video saved: %s\n', fullfile(pwd, o.file));
    end
end

%% ============ LOCAL FUNCTIONS ============
function dz = rhs(t, z, o, Fun)
% z = [x; th; x'; th']   ->   dz = [x'; th'; x''; th'']
    th = z(2);  thd = z(4);
    M = [o.m1 + o.m2,          o.m2*o.l*cos(th);
         o.m2*o.l*cos(th),     o.m2*o.l^2       ];
    h = [Fun(t) - o.k*z(1) + o.m2*o.l*thd^2*sin(th);
         -o.m2*o.g*o.l*sin(th)];
    dz = [z(3); z(4); M\h];
end

function print_table(name, eqN, eqL, XDD, THDD)
% Prints the terms of one equation side by side for Newton and Lagrange:
%   x'' coefficient | th'' coefficient | remaining terms | Lagrange/Newton ratio
    split = @(e) [diff(e, XDD); diff(e, THDD); simplify(subs(e, [XDD THDD], [0 0]))];
    pN = split(eqN);  pL = split(eqL);
    rows = {'x''''  coeff.', 'th'''' coeff.', 'remaining'};
    fprintf('--- %s ---\n', name);
    fprintf('%-16s | %-34s | %-40s | %s\n', 'Term', 'Newton', 'Lagrange', 'Ratio (L/N)');
    fprintf('%s\n', repmat('-', 1, 106));
    for i = 1:3
        if isequal(pN(i), sym(0)), r = '-'; else, r = char(simplify(pL(i)/pN(i))); end
        fprintf('%-16s | %-34s | %-40s | %s\n', rows{i}, char(pN(i)), char(pL(i)), r);
    end
    fprintf('\n');
end

function [x, y] = spring_xy(x1, x2, y0, nCoils, amp)
% Zigzag spring from x1 to x2 at height y0
    L = x2 - x1;  e = 0.08*L;
    xs = linspace(x1 + e, x2 - e, 2*nCoils + 1);
    ys = y0 + amp*[0, repmat([1 -1], 1, nCoils - 1), 1, 0];
    x = [x1, xs, x2];  y = [y0, ys, y0];
end
