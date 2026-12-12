function result = hw10_simulation(varargin)
% HW10: simulates and animates the spring-suspended block with a pendulum.
%
%   hw10_simulation
%   hw10_simulation('th0',90,'dy0',0)
%   hw10_simulation('gif','figures/animation.gif','fps',15,'tEnd',8)
%   r = hw10_simulation('show',false)     % results only

    p = inputParser;
    p.addParameter('mBlock', 2);   % kg, block M
    p.addParameter('mBob', 1);     % kg, pendulum mass m
    p.addParameter('l', 1);        % m
    p.addParameter('K', 60);       % N/m
    p.addParameter('g', 9.81);     % m/s^2
    p.addParameter('dy0', 0.15);   % m, initial offset from static equilibrium
    p.addParameter('th0', 40);     % deg
    p.addParameter('tEnd', 12);    % s
    p.addParameter('fps', 30);
    p.addParameter('show', true);
    p.addParameter('gif', '');
    p.parse(varargin{:});
    o = p.Results;
    o.M = o.mBlock;  o.m = o.mBob;

    yStatic = (o.M + o.m)*o.g/o.K;
    z0   = [yStatic + o.dy0; o.th0*pi/180; 0; 0];   % [y; theta; y'; theta']
    tk   = (0:1/o.fps:o.tEnd).';
    opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
    [t, z] = ode45(@(t,z) rhs(z, o), tk, z0, opts);

    y = z(:,1);  th = z(:,2);  yd = z(:,3);  thd = z(:,4);
    E = 0.5*(o.M+o.m)*yd.^2 - o.m*o.l*yd.*thd.*sin(th) + 0.5*o.m*o.l^2*thd.^2 ...
        + 0.5*o.K*y.^2 - (o.M+o.m)*o.g*y - o.m*o.g*o.l*cos(th);
    fprintf('Static deflection: %.3f m\n', yStatic);
    fprintf('Largest energy drift over %.1f s: %.2e J\n', o.tEnd, max(abs(E - E(1))));

    result = struct('t', t, 'y', y, 'theta', th, 'yd', yd, 'thetad', thd, 'E', E);

    makeGif = ~isempty(o.gif);
    if ~o.show && ~makeGif, return; end

    %% animation (y is positive downwards, so the plot uses -y)
    fig = figure('Name', 'HW10: spring block + pendulum', 'Color', 'w', ...
                 'Position', [60 60 1000 640], 'Visible', matlab.lang.OnOffSwitchState(o.show));

    L0 = 0.6;  bw = 0.4;  bh = 0.5;               % drawing sizes only
    yTop = L0 + bh;                               % ceiling height
    low  = max(y) + o.l + 0.25;

    ax1 = subplot(2,2,[1 3]); hold(ax1,'on'); axis(ax1,'equal'); axis(ax1,'off');
    xlim(ax1, [-o.l-0.2, o.l+0.2]);  ylim(ax1, [-low, yTop+0.15]);
    plot(ax1, [-0.4 0.4], [yTop yTop], 'k', 'LineWidth', 4);
    plot(ax1, -[1 1]*(bw/2+0.03), [yTop-0.25, -max(y)-0.1], 'k', 'LineWidth', 1.5);
    plot(ax1,  [1 1]*(bw/2+0.03), [yTop-0.25, -max(y)-0.1], 'k', 'LineWidth', 1.5);
    plot(ax1, [-o.l o.l], -[yStatic yStatic], ':', 'Color', [.5 .5 .5]);
    text(ax1, o.l, -yStatic+0.06, 'static eq.', 'Color', [.5 .5 .5], 'HorizontalAlignment', 'right');

    hSpring = plot(ax1, nan, nan, 'Color', [0 0 0 0.99], 'LineWidth', 1.5);
    hBlock  = patch(ax1, nan, nan, [0.85 0.1 0.2], 'EdgeColor', 'k', 'LineWidth', 1.5);
    hVert   = plot(ax1, nan, nan, '--', 'Color', [.5 .5 .5]);
    hTrace  = plot(ax1, nan, nan, '-', 'Color', [0.2 0.4 0.9 0.35], 'LineWidth', 1);
    hRod    = plot(ax1, nan, nan, 'k', 'LineWidth', 3);
    hBob    = plot(ax1, nan, nan, 'o', 'MarkerSize', 18, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
    hPin    = plot(ax1, nan, nan, 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k');
    hMtxt   = text(ax1, 0, 0, 'M', 'Color', 'w', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    text(ax1, 0.1, yTop-0.2, 'K', 'FontWeight', 'bold');
    hInfo   = title(ax1, '');

    ax2 = subplot(2,2,2); hold(ax2,'on'); grid(ax2,'on');
    hy = plot(ax2, nan, nan, 'Color', [0.10 0.45 0.85 0.99], 'LineWidth', 1.5);
    xlim(ax2, [0 o.tEnd]);  ylim(ax2, [min(y)-0.05, max(y)+0.05]);
    ylabel(ax2, 'y  [m]');  xlabel(ax2, 't  [s]');  title(ax2, 'Block displacement');

    ax3 = subplot(2,2,4); hold(ax3,'on'); grid(ax3,'on');
    hth = plot(ax3, nan, nan, 'Color', [0.90 0.40 0.05 0.99], 'LineWidth', 1.5);
    xlim(ax3, [0 o.tEnd]);  ylim(ax3, [-1 1]*max(1, 1.1*max(abs(th))*180/pi));
    ylabel(ax3, '\theta  [deg]');  xlabel(ax3, 't  [s]');  title(ax3, 'Pendulum angle');

    for i = 1:numel(t)
        if ~isvalid(fig), break; end
        pivot = -y(i);
        bx = o.l*sin(th(i));  by = pivot - o.l*cos(th(i));

        [sx, sy] = spring_xy(yTop, pivot + bh, 10, 0.07);
        set(hSpring, 'XData', sx, 'YData', sy);
        set(hBlock, 'XData', bw/2*[-1 1 1 -1], 'YData', pivot + [0 0 bh bh]);
        set(hMtxt, 'Position', [0, pivot + bh/2]);
        set(hVert, 'XData', [0 0], 'YData', [pivot, pivot - 0.6*o.l]);
        set(hRod, 'XData', [0 bx], 'YData', [pivot by]);
        set(hBob, 'XData', bx, 'YData', by);
        set(hPin, 'XData', 0, 'YData', pivot);
        k = max(1, i-45):i;
        set(hTrace, 'XData', o.l*sin(th(k)), 'YData', -y(k) - o.l*cos(th(k)));
        set(hInfo, 'String', sprintf('t = %5.2f s   y = %.3f m   \\theta = %+6.1f°', ...
            t(i), y(i), th(i)*180/pi));
        set(hy,  'XData', t(1:i), 'YData', y(1:i));
        set(hth, 'XData', t(1:i), 'YData', th(1:i)*180/pi);

        if makeGif
            frame = getframe(fig);
            [A, map] = rgb2ind(frame.cdata, 256);
            if i == 1
                imwrite(A, map, o.gif, 'gif', 'LoopCount', Inf, 'DelayTime', 1/o.fps);
            else
                imwrite(A, map, o.gif, 'gif', 'WriteMode', 'append', 'DelayTime', 1/o.fps);
            end
        else
            drawnow;  pause(1/o.fps);
        end
    end
    if makeGif, fprintf('GIF saved: %s\n', o.gif); end
end

function dz = rhs(z, o)
% Mass matrix form of the two equations of motion.
    y = z(1);  th = z(2);  yd = z(3);  thd = z(4);
    A = [o.M + o.m,            -o.m*o.l*sin(th);
         -o.m*o.l*sin(th),      o.m*o.l^2     ];
    b = [ o.m*o.l*thd^2*cos(th) - o.K*y + (o.M + o.m)*o.g;
         -o.m*o.g*o.l*sin(th) ];
    dz = [yd; thd; A\b];
end

function [x, y] = spring_xy(y1, y2, nCoils, amp)
    e  = 0.08*(y1 - y2);
    ys = linspace(y1 - e, y2 + e, 2*nCoils + 1);
    xs = amp*[0, repmat([1 -1], 1, nCoils - 1), 1, 0];
    x = [0, xs, 0];  y = [y1, ys, y2];
end
