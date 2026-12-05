% Makes figures/lqr_control.gif from the results of example3_lqr.m
% (LQR on top, no control below, x and theta traces at the bottom).
example3_lqr
close all

fps = 25;
tk  = (0:1/fps:tEnd).';
zk  = interp1(t, z, tk);
z0k = interp1(t0, z0, tk);
Fk  = interp1(t, F, tk);
file = fullfile('figures', 'lqr_control.gif');

red = [0.89 0 0.17];  gry = [0.55 0.55 0.55];
fig = figure('Color', 'w', 'Position', [100 100 900 640], 'DefaultLineLineJoin', 'chamfer');

ax = subplot(3,1,[1 2]); hold(ax, 'on'); axis(ax, 'equal', 'off');
wall = -0.7;  xlim(ax, [wall-0.05 1.3]);  ylim(ax, [-1.45 0.3]);
cw = 0.24; ch = 0.10;
rows = {0, -0.85};
for r = 1:2
    y = rows{r};
    plot(ax, [wall wall], y + [-0.1 0.15], 'k', 'LineWidth', 4);
    plot(ax, [wall 1.3], [y y] - ch/2 - 0.04, 'k', 'LineWidth', 1);
    plot(ax, [x_ref x_ref], y + [-0.12 0.12], ':', 'Color', [.4 .4 .4]);
end
text(ax, 1.05, 0.2, 'LQR', 'Color', red, 'FontWeight', 'bold', 'FontSize', 13);
text(ax, 1.05, -0.65, 'no control', 'Color', gry, 'FontWeight', 'bold', 'FontSize', 13);
text(ax, x_ref + 0.02, 0.17, 'x_{ref}', 'Color', [.4 .4 .4]);
cols = {red, gry};
for r = 1:2
    h(r).spring = plot(ax, nan, nan, 'k', 'LineWidth', 1.2);
    h(r).cart   = patch(ax, nan, nan, cols{r}, 'EdgeColor', 'k');
    h(r).rod    = plot(ax, nan, nan, 'k', 'LineWidth', 2.5);
    h(r).bob    = plot(ax, nan, nan, 'o', 'MarkerSize', 14, 'MarkerFaceColor', cols{r}, 'MarkerEdgeColor', 'k');
end
hF  = quiver(ax, 0, 0, 0, 0, 0, 'Color', 'k', 'LineWidth', 2, 'MaxHeadSize', 0.8);
hT  = title(ax, '');

bx = subplot(3,2,5); hold(bx, 'on'); grid(bx, 'on');
yline(bx, x_ref, 'k:');
hx0 = plot(bx, nan, nan, '--', 'Color', gry);
hx  = plot(bx, nan, nan, 'Color', red, 'LineWidth', 1.5);
xlim(bx, [0 tEnd]); ylim(bx, [-0.2 0.7]); xlabel(bx, 't [s]'); ylabel(bx, 'x [m]');

cx = subplot(3,2,6); hold(cx, 'on'); grid(cx, 'on');
hth0 = plot(cx, nan, nan, '--', 'Color', gry);
hth  = plot(cx, nan, nan, 'Color', red, 'LineWidth', 1.5);
xlim(cx, [0 tEnd]); ylim(cx, [-30 30]); xlabel(cx, 't [s]'); ylabel(cx, '\theta [deg]');

for i = 1:numel(tk)
    s = {zk(i,:), z0k(i,:)};
    for r = 1:2
        y = rows{r};  xc = s{r}(1);  th = s{r}(3);
        n = 10;  xs = linspace(wall, xc - cw/2, 2*n + 1);
        ys = y + 0.035*[0, repmat([1 -1], 1, n - 1), 1, 0];
        set(h(r).spring, 'XData', xs, 'YData', ys);
        set(h(r).cart, 'XData', xc + cw/2*[-1 1 1 -1], 'YData', y + ch/2*[-1 -1 1 1]);
        set(h(r).rod, 'XData', [xc, xc + l*sin(th)], 'YData', [y, y - l*cos(th)]);
        set(h(r).bob, 'XData', xc + l*sin(th), 'YData', y - l*cos(th));
    end
    set(hF, 'XData', zk(i,1) + sign(Fk(i))*cw/2, 'YData', 0, 'UData', Fk(i)*0.01, 'VData', 0);
    set(hT, 'String', sprintf('t = %4.1f s     F = %5.1f N', tk(i), Fk(i)));
    set(hx,  'XData', tk(1:i), 'YData', zk(1:i,1));
    set(hx0, 'XData', tk(1:i), 'YData', z0k(1:i,1));
    set(hth,  'XData', tk(1:i), 'YData', zk(1:i,3)*180/pi);
    set(hth0, 'XData', tk(1:i), 'YData', z0k(1:i,3)*180/pi);

    [A_, map] = rgb2ind(frame2im(getframe(fig)), 128);
    if i == 1
        imwrite(A_, map, file, 'gif', 'LoopCount', Inf, 'DelayTime', 1/fps);
    else
        imwrite(A_, map, file, 'gif', 'WriteMode', 'append', 'DelayTime', 1/fps);
    end
end
fprintf('GIF saved: %s\n', file);
