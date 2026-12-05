function result = example3_simulation(varargin)
%EXAMPLE3_SIMULATION  Simulation and animation of Example 3 (spring cart + pendulum).
%
%   The equations of motion come from example3_equations.m (this file contains
%   no dynamics). The Newton and the Lagrange equations are integrated
%   separately with ode45, and x'' and th'' of both methods are plotted in
%   different colors (Newton blue, Lagrange orange).
%
%   Usage:
%     example3_simulation                       % run with default values
%     example3_simulation('F0',0,'th0',60)      % no force, release from 60 degrees
%     example3_simulation('m1',5,'k',100)       % change mass and spring stiffness
%     example3_simulation('speed',0.5)          % play at half speed
%     example3_simulation('save',true)          % save example3_simulation.avi
%       (record the video in MATLAB with a display; in 'matlab -batch' mode
%        some frames can show broken, dashed-looking lines)
%     example3_simulation('gif','anim.gif','fps',15)  % save the animation as a GIF
%     r = example3_simulation('show',false);    % compute only, return results
%     r = example3_simulation('print',true);    % also print the derivation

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
    p.addParameter('file', 'example3_simulation.avi');
    p.addParameter('print', false); % print the derivation and comparison
    p.addParameter('gif', '');      % GIF file name to save the animation ('' = no GIF)
    p.parse(varargin{:});
    o = p.Results;

    %% ============ 1) EQUATIONS OF MOTION (from example3_equations.m) ============
    eq   = example3_equations(o.print);
    accN = eq.acc_newton;            % Newton:   [x''; th''] = accN(z, F, par)
    accL = eq.acc_lagrange;          % Lagrange: [x''; th''] = accL(z, F, par)
    pv   = [o.m1 o.m2 o.l o.k o.g];
    same = eq.same;  EOM_lagrange = eq.EOM_lagrange;

    %% ============ 2) NUMERICAL SOLUTION (Newton and Lagrange separately) ============
    Fun  = @(t) o.F0*sin(o.w*t);
    opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
    z0   = [o.x0; o.th0*pi/180; 0; 0];                    % [x; th; x'; th']
    tOut = linspace(0, o.tEnd, max(2, round(o.tEnd*200)+1)).';
    [t, zN] = ode45(@(t,z) [z(3:4); accN(z, Fun(t), pv)], tOut, z0, opts);
    [~, zL] = ode45(@(t,z) [z(3:4); accL(z, Fun(t), pv)], tOut, z0, opts);

    % Accelerations of each method along its own solution
    n = numel(t);  aN = zeros(n,2);  aL = zeros(n,2);
    for i = 1:n
        aN(i,:) = accN(zN(i,:).', Fun(t(i)), pv).';
        aL(i,:) = accL(zL(i,:).', Fun(t(i)), pv).';
    end
    fprintf('Largest difference Newton - Lagrange over %.1f s:\n', o.tEnd);
    fprintf('   x   : %.2e m        th  : %.2e rad\n', max(abs(zN(:,1)-zL(:,1))), max(abs(zN(:,2)-zL(:,2))));
    fprintf('   x'''' : %.2e m/s^2    th'''': %.2e rad/s^2\n\n', max(abs(aN(:,1)-aL(:,1))), max(abs(aN(:,2)-aL(:,2))));

    % Motion (Lagrange solution), T and N (Newton formulas)
    x = zL(:,1); th = zL(:,2); thd = zL(:,4); xdd = aL(:,1);
    Trod  = o.m2*(o.g*cos(th) + o.l*thd.^2 - xdd.*sin(th));
    Nnorm = o.m1*o.g + Trod.*cos(th);

    result = struct('t',t,'x',x,'th',th,'xd',zL(:,3),'thd',thd, ...
                    'xdd_newton',aN(:,1),'thdd_newton',aN(:,2), ...
                    'xdd_lagrange',aL(:,1),'thdd_lagrange',aL(:,2), ...
                    'x_newton',zN(:,1),'th_newton',zN(:,2), ...
                    'T',Trod,'N',Nnorm,'EOM',EOM_lagrange,'same_as_newton',same);


    makeGif = ~isempty(o.gif);
    if ~o.show && ~o.save && ~makeGif, return; end

    %% ============ 3) ANIMATION ============
    fig = figure('Name','Example 3: spring cart + pendulum','Color','w', ...
                 'Position',[60 40 1000 900],'Visible',matlab.lang.OnOffSwitchState(o.show));

    % --- Top panel: mechanism ---
    ax1 = subplot(4,2,[1 4]); hold(ax1,'on'); axis(ax1,'equal'); axis(ax1,'off');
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

    % --- Middle panel: x(t) and theta(t) ---
    ax2 = subplot(4,2,[5 6]); hold(ax2,'on'); grid(ax2,'on');
    yyaxis(ax2,'left');  hx  = plot(ax2,nan,nan,'LineWidth',1.6); ylabel(ax2,'x  [m]');
    ylim(ax2,[-1 1]*max(1e-3,1.1*max(abs(x))));
    yyaxis(ax2,'right'); hth = plot(ax2,nan,nan,'LineWidth',1.6); ylabel(ax2,'\theta  [deg]');
    ylim(ax2,[-1 1]*max(1,1.1*max(abs(th))*180/pi));
    xlim(ax2,[0 o.tEnd]); xlabel(ax2,'t  [s]');
    legend(ax2,{'x(t)','\theta(t)'},'Location','northeast');

    % --- Bottom panels: x'' and theta'', Newton vs Lagrange ---
    cN = [0.10 0.45 0.85];          % Newton:   blue, thick solid line
    cL = [0.90 0.40 0.05];          % Lagrange: orange, thin dashed line on top
    ax3 = subplot(4,2,7); hold(ax3,'on'); grid(ax3,'on');
    hxN = plot(ax3,nan,nan,'-','Color',cN,'LineWidth',4);
    hxL = plot(ax3,nan,nan,'--','Color',cL,'LineWidth',1.8);
    pxN = plot(ax3,nan,nan,'o','Color',cN,'MarkerFaceColor',cN,'MarkerSize',9);
    pxL = plot(ax3,nan,nan,'o','Color',cL,'MarkerFaceColor',cL,'MarkerSize',5);
    xlim(ax3,[0 o.tEnd]);  ylim(ax3,[-1 1]*max(1e-3,1.15*max(abs([aN(:,1); aL(:,1)]))));
    xlabel(ax3,'t  [s]');  ylabel(ax3,'$\ddot x$  [m/s$^2$]','Interpreter','latex');
    legend(ax3,[hxN hxL],{'Newton','Lagrange'},'Location','northeast');
    tx = title(ax3,'');
    ax4 = subplot(4,2,8); hold(ax4,'on'); grid(ax4,'on');
    hthN = plot(ax4,nan,nan,'-','Color',cN,'LineWidth',4);
    hthL = plot(ax4,nan,nan,'--','Color',cL,'LineWidth',1.8);
    pthN = plot(ax4,nan,nan,'o','Color',cN,'MarkerFaceColor',cN,'MarkerSize',9);
    pthL = plot(ax4,nan,nan,'o','Color',cL,'MarkerFaceColor',cL,'MarkerSize',5);
    xlim(ax4,[0 o.tEnd]);  ylim(ax4,[-1 1]*max(1e-3,1.15*max(abs([aN(:,2); aL(:,2)]))));
    xlabel(ax4,'t  [s]');  ylabel(ax4,'$\ddot\theta$  [rad/s$^2$]','Interpreter','latex');
    legend(ax4,[hthN hthL],{'Newton','Lagrange'},'Location','northeast');
    tth = title(ax4,'');

    % Equally spaced frames
    tk = (0:1/o.fps:o.tEnd).';
    zk = interp1(t, [x th Trod Nnorm aN aL], tk);   % aN, aL: [x'' th'']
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
        % Accelerations: Newton (blue) and Lagrange (orange)
        set(hxN,'XData',tk(1:i),'YData',zk(1:i,5));   set(hxL,'XData',tk(1:i),'YData',zk(1:i,7));
        set(hthN,'XData',tk(1:i),'YData',zk(1:i,6));  set(hthL,'XData',tk(1:i),'YData',zk(1:i,8));
        set(pxN,'XData',tk(i),'YData',zk(i,5));       set(pxL,'XData',tk(i),'YData',zk(i,7));
        set(pthN,'XData',tk(i),'YData',zk(i,6));      set(pthL,'XData',tk(i),'YData',zk(i,8));
        set(tx,'String',sprintf('{\\color[rgb]{%g %g %g}Newton %+7.3f}   {\\color[rgb]{%g %g %g}Lagrange %+7.3f}', ...
            cN, zk(i,5), cL, zk(i,7)));
        set(tth,'String',sprintf('{\\color[rgb]{%g %g %g}Newton %+7.3f}   {\\color[rgb]{%g %g %g}Lagrange %+7.3f}', ...
            cN, zk(i,6), cL, zk(i,8)));

        if o.save || makeGif
            frame = getframe(fig);
            if o.save, writeVideo(vw, frame); end
            if makeGif                                  % GIF: 256 colors, loops forever
                [A, map] = rgb2ind(frame.cdata, 256);
                if i == 1
                    imwrite(A, map, o.gif, 'gif', 'LoopCount', Inf, 'DelayTime', 1/o.fps);
                else
                    imwrite(A, map, o.gif, 'gif', 'WriteMode', 'append', 'DelayTime', 1/o.fps);
                end
            end
        else
            drawnow;  pause(1/(o.fps*o.speed));
        end
    end
    if o.save
        close(vw);  fprintf('Video saved: %s\n', fullfile(pwd, o.file));
    end
    if makeGif
        fprintf('GIF saved: %s\n', fullfile(pwd, o.gif));
    end
end

%% ============ LOCAL FUNCTIONS ============
function [x, y] = spring_xy(x1, x2, y0, nCoils, amp)
% Zigzag spring from x1 to x2 at height y0
    L = x2 - x1;  e = 0.08*L;
    xs = linspace(x1 + e, x2 - e, 2*nCoils + 1);
    ys = y0 + amp*[0, repmat([1 -1], 1, nCoils - 1), 1, 0];
    x = [x1, xs, x2];  y = [y0, ys, y0];
end
