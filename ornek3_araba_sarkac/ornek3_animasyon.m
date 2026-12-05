function sonuc = ornek3_animasyon(varargin)
%ORNEK3_ANIMASYON  ME502 "Lagrangian examples" Ornek 3: yayli araba + sarkac.
%
%   Sistem (slayt 5-11):
%
%       duvar --[ k yayi ]-- [ araba m1 ] --> F(t)        (surtunmesiz ray)
%                                 |
%                                 |  l   (kutlesiz cubuk)
%                                 |
%                                 o m2   (sarkac kutlesi)
%
%   Genellestirilmis koordinatlar:  x  = arabanin yer degistirmesi (saga +)
%                                   th = sarkacin dusey ile acisi   (saga +)
%
%   Bu dosya sirasiyla:
%     1) Hareket denklemlerini LAGRANGE ile sembolik olarak turetir.
%     2) Ayni denklemleri NEWTON (serbest cisim) ile sembolik olarak turetir.
%     3) Iki sonucu terim terim karsilastirir (tablo) ve ayni oldugunu kontrol eder.
%     4) Denklemleri ode45 ile cozer.
%     5) Newton'un ek olarak verdigi cubuk kuvveti T ve zemin tepkisi N'yi hesaplar.
%     6) Sistemi canlandirir (istenirse video olarak kaydeder).
%
%   Kullanim:
%     ornek3_animasyon                         % varsayilan degerlerle calistir
%     ornek3_animasyon('F0',0,'th0',60)        % kuvvet yok, 60 derece birak
%     ornek3_animasyon('hiz',0.5)              % yari hizda oynat
%     ornek3_animasyon('kaydet',true)          % ornek3_animasyon.avi kaydet
%       (videoyu normal, ekranli MATLAB'da kaydet; 'matlab -batch' modunda
%        kareler kesik cizgili cikabiliyor)
%     s = ornek3_animasyon('goster',false);    % sadece hesapla, sonucu al
%
%   Kaynak: notes/6_Bolum 5_1 Lagrangian examples.pdf, slayt 5-11
%           (1_merged.pdf s. 204-210). Slayt 11'deki matriste theta'^2
%           teriminin isareti hatali (+ yazilmis, dogrusu -); asagida dogrusu var.

    %% ============ 0) PARAMETRELER ============
    p = inputParser;
    p.addParameter('m1', 2);       % araba kutlesi            [kg]
    p.addParameter('m2', 1);       % sarkac kutlesi           [kg]
    p.addParameter('l', 0.5);      % cubuk boyu               [m]
    p.addParameter('k', 40);       % yay sabiti               [N/m]
    p.addParameter('g', 9.81);     % yercekimi                [m/s^2]
    p.addParameter('F0', 5);       % kuvvet genligi           [N]
    p.addParameter('w', 4);        % kuvvet frekansi          [rad/s]  F = F0*sin(w*t)
    p.addParameter('x0', 0);       % baslangic konumu         [m]
    p.addParameter('th0', 25);     % baslangic acisi          [derece]
    p.addParameter('tSon', 12);    % simulasyon suresi        [s]
    p.addParameter('fps', 30);     % animasyon kare hizi
    p.addParameter('hiz', 1);      % oynatma hizi carpani
    p.addParameter('goster', true);
    p.addParameter('kaydet', false);
    p.addParameter('dosya', 'ornek3_animasyon.avi');
    p.parse(varargin{:});
    o = p.Results;

    %% ============ 1) LAGRANGE ILE TURETIM ============
    % Semboller: X = x, TH = theta, XD = x', THD = theta', XDD = x'', THDD = theta''
    syms m1 m2 l k g F real
    % (syms yerine sym: MATLAB'da 'THD' gibi adlar baska fonksiyonlarla cakisiyor)
    X    = sym('x','real');      TH   = sym('theta','real');
    XD   = sym('xd','real');     THD  = sym('thetad','real');
    XDD  = sym('xdd','real');    THDD = sym('thetadd','real');
    q   = [X; TH];      qd  = [XD; THD];      qdd = [XDD; THDD];

    % 1a) Konumlar (eksen: x saga, y yukari, orijin x = 0 iken pim)
    r1 = [X; 0];                              % araba (pim)
    r2 = [X + l*sin(TH); -l*cos(TH)];         % sarkac ucu

    % 1b) Hizlar: v = (dr/dq) * q'   (zincir kurali)
    v1 = jacobian(r1, q) * qd;
    v2 = jacobian(r2, q) * qd;

    % 1c) Enerjiler
    T = simplify(1/2*m1*(v1.'*v1) + 1/2*m2*(v2.'*v2));   % kinetik
    V = 1/2*k*X^2 + m2*g*l*(1 - cos(TH));                % yay + yercekimi
    L = T - V;

    % 1d) Genellestirilmis kuvvetler: Q_i = F . dr1/dq_i   (F arabada, x yonunde)
    Q = jacobian(r1, q).' * [F; 0];                      % = [F; 0]

    % 1e) Lagrange denklemi: d/dt(dL/dq') - dL/dq = Q
    %     d/dt(f) = df/dq * q' + df/dq' * q''   (f, q ve q''ye bagli)
    dLdqd = jacobian(L, qd).';
    ddt   = jacobian(dLdqd, q)*qd + jacobian(dLdqd, qd)*qdd;
    EOM_lagrange = simplify(ddt - jacobian(L, q).' - Q);  % = 0

    %% ============ 2) NEWTON ILE TURETIM ============
    Tc = sym('T','real');  N = sym('N','real');                % Tc: cubuk kuvveti (cekme +), N: zemin tepkisi
    a1 = [XDD; 0];
    % m2'nin ivmesi: a2 = a_pim + alfa x r + w x (w x r)   (rijit cisim, slayt 13)
    rr  = [l*sin(TH); -l*cos(TH); 0];
    w   = [0; 0; THD];   alfa = [0; 0; THDD];
    a2  = [XDD; 0; 0] + cross(alfa, rr) + cross(w, cross(w, rr));
    a2  = a2(1:2);

    u = [-sin(TH); cos(TH)];      % m2'den pime dogru birim vektor (cubuk dogrultusu)
    % Araba:  F - k x + (cubugun arabayi cekmesi) + N - m1 g = m1 a1
    esitA = [F - k*X; N - m1*g] + Tc*(-u) - m1*a1;     % = 0   (A1, A2)
    % Sarkac: T (pime dogru) + agirlik = m2 a2
    esitB = Tc*u + [0; -m2*g] - m2*a2;                 % = 0   (B1, B2)

    % T'yi yok et:
    %   x denklemi  = A1 + B1                          (T birbirini goturur)
    %   th denklemi = (B1*cos + B2*sin) / m2           (cubuga dik bilesen, T duser)
    %                 -> sade bicim:  l*th'' + x''*cos(th) + g*sin(th) = 0
    e_th = [cos(TH); sin(TH)];
    EOM_newton = simplify([ -(esitA(1) + esitB(1));
                            -(e_th.'*esitB)/m2 ]);

    %% ============ 2b) KARSILASTIRMA: NEWTON vs LAGRANGE ============
    fprintf('\n=== Ornek 3: yayli araba + sarkac ===\n\n');
    fprintf('NEWTON   x  denklemi : %s = 0\n', char(collect(EOM_newton(1),   [XDD THDD])));
    fprintf('LAGRANGE x  denklemi : %s = 0\n', char(collect(EOM_lagrange(1), [XDD THDD])));
    fprintf('NEWTON   th denklemi : %s = 0\n', char(collect(EOM_newton(2),   [XDD THDD])));
    fprintf('LAGRANGE th denklemi : %s = 0\n\n', char(collect(EOM_lagrange(2), [XDD THDD])));

    adlar = {'x denklemi', 'th denklemi'};
    oran  = sym(zeros(2,1));
    for e = 1:2
        tablo_yaz(adlar{e}, EOM_newton(e), EOM_lagrange(e), XDD, THDD);
        oran(e) = simplify(EOM_lagrange(e) / EOM_newton(e));
    end
    % Lagrange = oran * Newton  ise iki denklem ayni (oran sabit, sifirdan farkli)
    ayni = isAlways(simplify(EOM_lagrange(1) - EOM_newton(1)) == 0) && ...
           isAlways(simplify(EOM_lagrange(2) - m2*l*EOM_newton(2)) == 0);
    fprintf('Lagrange / Newton orani:  x: %s    th: %s\n', char(oran(1)), char(oran(2)));
    fprintf('Newton ile ayni mi?  : %s  (th denklemi sadece m2*l ile carpilmis)\n', string(ayni));

    % --- th denklemi: Newton x m2*l = Lagrange,  Lagrange / m2*l = Newton ---
    carpan = m2*l;
    tN = children(expand(EOM_newton(2)));   tN = [tN{:}];   % Newton terimleri
    tL = children(expand(EOM_lagrange(2))); tL = [tL{:}];   % Lagrange terimleri
    fprintf('\n--- th denklemi: m2*l ile carpma / bolme ---\n');
    fprintf('Newton   x m2*l, terim terim:\n');
    for i = 1:numel(tN)
        fprintf('   m2*l * (%s)  =  %s\n', char(tN(i)), char(simplify(carpan*tN(i))));
    end
    fprintf('   Newton x m2*l   : %s = 0\n', char(collect(expand(carpan*EOM_newton(2)), [XDD THDD])));
    fprintf('   Lagrange        : %s = 0\n', char(collect(EOM_lagrange(2), [XDD THDD])));
    fprintf('   Esit mi?        : %s\n', string(isAlways(expand(carpan*EOM_newton(2)) == expand(EOM_lagrange(2)))));
    fprintf('Lagrange / m2*l, terim terim:\n');
    for i = 1:numel(tL)
        fprintf('   (%s) / (m2*l)  =  %s\n', char(tL(i)), char(simplify(tL(i)/carpan)));
    end
    fprintf('   Lagrange / m2*l : %s = 0\n', char(collect(expand(EOM_lagrange(2)/carpan), [XDD THDD])));
    fprintf('   Newton          : %s = 0\n', char(collect(EOM_newton(2), [XDD THDD])));
    fprintf('   Esit mi?        : %s\n', string(isAlways(expand(EOM_lagrange(2)/carpan) == expand(EOM_newton(2)))));
    fprintf('   (m2*l ~= 0 ve sag taraf 0 oldugu icin carpma/bolme cozumu degistirmez)\n\n');

    % Newton'un fazladan verdigi: T ve N (ivmeler biliniyorsa)
    TN = solve([esitB.'*u == 0, esitA(2) == 0], [Tc, N]);
    fprintf('Cubuk kuvveti T      : %s\n', char(simplify(TN.T)));
    fprintf('Zemin tepkisi N      : %s\n\n', char(simplify(TN.N)));

    %% ============ 3) SAYISAL COZUM ============
    % M(q) q'' = h(q, q', t)   bicimi (elle yazilmis, yukaridaki denklemlerle ayni):
    %   [m1+m2       m2 l cos th] [x'' ]   [F - k x + m2 l th'^2 sin th]
    %   [m2 l cos th m2 l^2     ] [th''] = [-m2 g l sin th            ]
    Fun = @(t) o.F0*sin(o.w*t);
    opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
    z0 = [o.x0; o.th0*pi/180; 0; 0];                      % [x; th; x'; th']
    [t, z] = ode45(@(t,z) sag_taraf(t,z,o,Fun), [0 o.tSon], z0, opts);

    % Ivmeler, T ve N (her an)
    n = numel(t);  ivme = zeros(n,2);
    for i = 1:n
        d = sag_taraf(t(i), z(i,:).', o, Fun);  ivme(i,:) = d(3:4).';
    end
    x = z(:,1); th = z(:,2); thd = z(:,4); xdd = ivme(:,1);
    Tcub = o.m2*(o.g*cos(th) + o.l*thd.^2 - xdd.*sin(th));
    Nzem = o.m1*o.g + Tcub.*cos(th);

    sonuc = struct('t',t,'x',x,'th',th,'xd',z(:,3),'thd',thd, ...
                   'T',Tcub,'N',Nzem,'EOM',EOM_lagrange,'newton_ayni',ayni);

    if ~o.goster && ~o.kaydet, return; end

    %% ============ 4) ANIMASYON ============
    fig = figure('Name','Ornek 3: yayli araba + sarkac','Color','w', ...
                 'Position',[80 80 1000 700],'Visible',matlab.lang.OnOffSwitchState(o.goster));

    % --- Ust panel: mekanizma ---
    ax1 = subplot(3,1,[1 2]); hold(ax1,'on'); axis(ax1,'equal'); axis(ax1,'off');
    duvar = -0.9;  xmax = max(abs(x)) + o.l + 0.3;
    xlim(ax1,[duvar-0.05, xmax]);  ylim(ax1,[-o.l-0.25, 0.35]);
    cw = 0.30; ch = 0.14; yr = 0;                   % araba eni, boyu, ray yuksekligi
    plot(ax1,[duvar duvar],[-0.02 0.3],'k','LineWidth',4);           % duvar
    plot(ax1,[duvar xmax],[yr yr],'k','LineWidth',1.5);               % ray
    plot(ax1,[duvar xmax],[yr yr]-0.02,'k','LineWidth',1.5);
    plot(ax1,[0 0],[yr-0.06 yr-0.03],'Color',[.5 .5 .5]);             % x = 0 isareti
    text(ax1,0.02,yr-0.06,'x = 0','HorizontalAlignment','left','Color',[.5 .5 .5]);

    hYay   = plot(ax1,nan,nan,'k','LineWidth',1.5);
    hAraba = patch(ax1,nan,nan,[0.85 0.1 0.2],'EdgeColor','k','LineWidth',1.5);
    hTek1  = plot(ax1,nan,nan,'o','MarkerSize',8,'MarkerFaceColor',[.4 .4 .4],'MarkerEdgeColor','k');
    hTek2  = plot(ax1,nan,nan,'o','MarkerSize',8,'MarkerFaceColor',[.4 .4 .4],'MarkerEdgeColor','k');
    hDusey = plot(ax1,nan,nan,':','Color',[.5 .5 .5]);
    hCubuk = plot(ax1,nan,nan,'k','LineWidth',3);
    hIz    = plot(ax1,nan,nan,'-','Color',[0.2 0.4 0.9 0.35],'LineWidth',1);
    hKutle = plot(ax1,nan,nan,'o','MarkerSize',18,'MarkerFaceColor','k','MarkerEdgeColor','k');
    hPim   = plot(ax1,nan,nan,'o','MarkerSize',6,'MarkerFaceColor','w','MarkerEdgeColor','k');
    hF     = quiver(ax1,0,0,0,0,0,'Color',[0.85 0.1 0.2],'LineWidth',2.5,'MaxHeadSize',0.8);
    hT     = quiver(ax1,0,0,0,0,0,'Color',[0.1 0.35 0.8],'LineWidth',2.5,'MaxHeadSize',0.8);
    hFtxt  = text(ax1,0,0,'F','Color',[0.85 0.1 0.2],'FontWeight','bold');
    hTtxt  = text(ax1,0,0,'T','Color',[0.1 0.35 0.8],'FontWeight','bold');
    hBilgi = text(ax1,duvar+0.05,0.30,'','FontName','monospaced','FontSize',11);
    title(ax1,'Örnek 3: yaylı araba + sarkaç  (Lagrange = Newton)');

    % --- Alt panel: x(t) ve theta(t) ---
    ax2 = subplot(3,1,3); hold(ax2,'on'); grid(ax2,'on');
    yyaxis(ax2,'left');  hx  = plot(ax2,nan,nan,'LineWidth',1.6); ylabel(ax2,'x  [m]');
    ylim(ax2,[-1 1]*max(1e-3,1.1*max(abs(x))));
    yyaxis(ax2,'right'); hth = plot(ax2,nan,nan,'LineWidth',1.6); ylabel(ax2,'\theta  [derece]');
    ylim(ax2,[-1 1]*max(1,1.1*max(abs(th))*180/pi));
    xlim(ax2,[0 o.tSon]); xlabel(ax2,'t  [s]');
    legend(ax2,{'x(t)','\theta(t)'},'Location','northeast');

    % Esit aralikli kareler
    tk = (0:1/o.fps:o.tSon).';
    zk = interp1(t, [x th Tcub Nzem], tk);
    olcekF = 0.03;  olcekT = 0.012;                 % ok boylari [m/N]

    if o.kaydet
        vw = VideoWriter(o.dosya, 'Motion JPEG AVI');
        vw.FrameRate = o.fps;  open(vw);
    end
    izX = nan(numel(tk),1); izY = izX;
    for i = 1:numel(tk)
        if ~isvalid(fig), break; end
        xi = zk(i,1); thi = zk(i,2); Ti = zk(i,3); Ni = zk(i,4); Fi = Fun(tk(i));
        px = xi;  py = yr + ch/2 + 0.02;            % pim (araba ortasi)
        bx = px + o.l*sin(thi);  by = py - o.l*cos(thi);

        [sx, sy] = yay_ciz(duvar, px - cw/2, py, 10, 0.03);
        set(hYay,'XData',sx,'YData',sy);
        set(hAraba,'XData',px + cw/2*[-1 1 1 -1],'YData',yr + 0.03 + [0 0 ch ch]);
        set(hTek1,'XData',px - cw/3,'YData',yr + 0.02);
        set(hTek2,'XData',px + cw/3,'YData',yr + 0.02);
        set(hDusey,'XData',[px px],'YData',[py py - o.l - 0.05]);
        set(hCubuk,'XData',[px bx],'YData',[py by]);
        set(hKutle,'XData',bx,'YData',by);
        set(hPim,'XData',px,'YData',py);
        izX(i) = bx; izY(i) = by;
        set(hIz,'XData',izX(max(1,i-60):i),'YData',izY(max(1,i-60):i));

        % F oku: arabanin sag (F>0) ya da sol (F<0) yuzunden
        fx0 = px + sign(Fi + eps)*cw/2;
        set(hF,'XData',fx0,'YData',py,'UData',Fi*olcekF,'VData',0);
        set(hFtxt,'Position',[fx0 + Fi*olcekF/2, py + 0.05]);
        % T oku: m2 uzerinde, pime dogru
        ux = -sin(thi); uy = cos(thi);
        set(hT,'XData',bx,'YData',by,'UData',Ti*olcekT*ux,'VData',Ti*olcekT*uy);
        set(hTtxt,'Position',[bx + Ti*olcekT*ux - 0.05, by + Ti*olcekT*uy]);

        set(hBilgi,'String',sprintf('t = %5.2f s   x = %+6.3f m   \\theta = %+6.1f°   T = %5.1f N   N = %5.1f N', ...
            tk(i), xi, thi*180/pi, Ti, Ni));
        set(hx,'XData',tk(1:i),'YData',zk(1:i,1));
        set(hth,'XData',tk(1:i),'YData',zk(1:i,2)*180/pi);

        if o.kaydet
            writeVideo(vw, getframe(fig));
        else
            drawnow;  pause(1/(o.fps*o.hiz));
        end
    end
    if o.kaydet
        close(vw);  fprintf('Video kaydedildi: %s\n', fullfile(pwd, o.dosya));
    end
end

%% ============ YEREL FONKSIYONLAR ============
function dz = sag_taraf(t, z, o, Fun)
% z = [x; th; x'; th']   ->   dz = [x'; th'; x''; th'']
    th = z(2);  thd = z(4);
    M = [o.m1 + o.m2,          o.m2*o.l*cos(th);
         o.m2*o.l*cos(th),     o.m2*o.l^2       ];
    h = [Fun(t) - o.k*z(1) + o.m2*o.l*thd^2*sin(th);
         -o.m2*o.g*o.l*sin(th)];
    dz = [z(3); z(4); M\h];
end

function tablo_yaz(ad, eqN, eqL, XDD, THDD)
% Bir denklemin terimlerini Newton ve Lagrange icin yan yana yazar:
%   x'' katsayisi | th'' katsayisi | geri kalan terimler | Lagrange/Newton orani
    parca = @(e) [diff(e, XDD); diff(e, THDD); simplify(subs(e, [XDD THDD], [0 0]))];
    pN = parca(eqN);  pL = parca(eqL);
    satir = {'x''''  katsayisi', 'th'''' katsayisi', 'geri kalan'};
    fprintf('--- %s ---\n', ad);
    fprintf('%-16s | %-34s | %-40s | %s\n', 'Terim', 'Newton', 'Lagrange', 'Oran (L/N)');
    fprintf('%s\n', repmat('-', 1, 106));
    for i = 1:3
        if isequal(pN(i), sym(0)), r = '-'; else, r = char(simplify(pL(i)/pN(i))); end
        fprintf('%-16s | %-34s | %-40s | %s\n', satir{i}, char(pN(i)), char(pL(i)), r);
    end
    fprintf('\n');
end

function [x, y] = yay_ciz(x1, x2, y0, nTur, genlik)
% x1'den x2'ye zikzak yay ciz
    L = x2 - x1;  uc = 0.08*L;
    xs = linspace(x1 + uc, x2 - uc, 2*nTur + 1);
    ys = y0 + genlik*[0, repmat([1 -1], 1, nTur - 1), 1, 0];
    x = [x1, xs, x2];  y = [y0, ys, y0];
end
