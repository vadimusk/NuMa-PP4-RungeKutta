%% Programmierprojekt 4 – Aufgabe 4: Steifheitsquotient beim Van-der-Pol-Oszillator
% x'' - mu (1 - x^2) x' + x = 0  als System für y = (x, v), v = x':
%   f(y) = [v; mu (1 - x^2) v - x],   J_f(y) = [0 1; -2 mu x v - 1, mu (1 - x^2)]
% Teil 1: Referenzlösungen (Gauß, h = 0.001) für mu = 1, 10, 100, Eigenwerte von J_f, Steifheitsquotient
% Teil 2: mu = 100, (i) langsamer Abschnitt und (ii) Sprung: Vorhersage und Test mit RK4 und Gauß

clear; close all; clc;
warning('off', 'backtrace');    % Warnungen von fsolve einzeilig ausgeben

[Ag, bg, cg] = tableau('gauss');
[A4, b4, c4] = tableau('rk4');
h_ref = 0.001;
mus = [1 10 100];
Ts  = [8 22 180];       % etwas mehr als eine Periode (Perioden ca. 6.7, 19.1 und 163)

%% Teil 1: Referenzlösungen (dauert ca. 2 min, daher in referenz_a4.mat gespeichert)
if exist('referenz_a4.mat', 'file')
    load('referenz_a4.mat', 'ref');
else
    ref = struct('ts', {}, 'Y', {});
    for m = 1:3
        mu = mus(m);
        f = @(t, y) [y(2); mu*(1 - y(1)^2)*y(2) - y(1)];
        J = @(t, y) [0 1; -2*mu*y(1)*y(2) - 1, mu*(1 - y(1)^2)];
        tic;
        [ref(m).ts, ref(m).Y] = loese(f, J, Ag, bg, cg, [2; 0], Ts(m), round(Ts(m) / h_ref));
        fprintf('Referenz mu = %3d: %d Schritte, %.1f s\n', mu, round(Ts(m) / h_ref), toc);
    end
    save('referenz_a4.mat', 'ref');
end

figure('Name', 'Aufgabe 4: Van der Pol', 'Position', [50 50 1450 800]);
fprintf('Eigenwerte entlang der Referenzlösung (|lambda_1| >= |lambda_2|):\n');
for m = 1:3
    mu = mus(m);
    J  = @(t, y) [0 1; -2*mu*y(1)*y(2) - 1, mu*(1 - y(1)^2)];
    ts = ref(m).ts;
    L  = eigenwerte(J, ts, ref(m).Y);
    L  = sort(L, 1, 'descend', 'ComparisonMethod', 'abs');
    quot = abs(L(1, :)) ./ abs(L(2, :));

    % Hinterlegt: h*lambda_i(t) außerhalb des Stabilitätsgebiets von RK4 mit h = 0.01 (wie Folie 13)
    aussen = ausserhalb(L, 0.01, A4, b4, c4);

    subplot(3, 3, m);
    hinterlegen(ts, aussen); hold on;
    plot(ts, ref(m).Y(1, :), 'LineWidth', 1.3);
    grid on; ylabel('x'); xlim([0 Ts(m)]);
    title(sprintf('\\mu = %d', mu));

    subplot(3, 3, 3 + m);
    hinterlegen(ts, aussen); hold on;
    p = semilogy(ts, abs(L(1, :)), ts, abs(L(2, :)), 'LineWidth', 1.3);
    set(gca, 'YScale', 'log');
    grid on; ylabel('|\lambda_i|'); xlim([0 Ts(m)]);
    legend(p, '|\lambda_1|', '|\lambda_2|', 'Location', 'best');

    subplot(3, 3, 6 + m);
    hinterlegen(ts, aussen); hold on;
    semilogy(ts, quot, 'LineWidth', 1.3);
    set(gca, 'YScale', 'log');
    grid on; ylabel('|\lambda_1| / |\lambda_2|'); xlabel('t'); xlim([0 Ts(m)]);

    [qmax, jq] = max(quot);
    fprintf(['  mu = %3d: |lambda_1| zwischen %.2g und %.2g, |lambda_2| zwischen %.2g und %.2g\n' ...
             '            max. Quotient %.2g bei t = %.2f: |lambda_1| = %.3g, |lambda_2| = %.3g\n' ...
             '            Median: |lambda_1| = %.3g, |lambda_2| = %.3g, Quotient %.3g\n' ...
             '            RK4 mit h = 0.01 instabil auf %.1f %% der Zeit\n'], ...
        mu, min(abs(L(1, :))), max(abs(L(1, :))), min(abs(L(2, :))), max(abs(L(2, :))), ...
        qmax, ts(jq), abs(L(1, jq)), abs(L(2, jq)), ...
        median(abs(L(1, :))), median(abs(L(2, :))), median(quot), 100 * mean(aussen));
end
speichere_plot('a4_vanderpol.png');

%% Teil 2: mu = 100, Vorhersage und Test
mu  = 100;
f   = @(t, y) [y(2); mu*(1 - y(1)^2)*y(2) - y(1)];
J   = @(t, y) [0 1; -2*mu*y(1)*y(2) - 1, mu*(1 - y(1)^2)];
tol = 1e-3;

abschnitte = {'(i) langsamer Abschnitt', '(ii) Sprung'};
y0s = {[2; 0], [1; -0.222]};
Tab = [50 0.4];
ks  = {6:14, 0:12};                % h <= 1 verlangt N >= T, also bei T = 50 erst ab 2^6

% Stabilitätsgrenze von RK4 auf der negativen reellen Achse
x_grenz = fzero(@(x) abs(stabilitaetsfunktion(A4, b4, c4, x)) - 1, [-3 -2.5]);

% einmal aufwärmen, damit die erste Zeitmessung nicht das Laden von fsolve enthält
loese(f, J, Ag, bg, cg, [2; 0], 50, 64);
loese(f, J, A4, b4, c4, [2; 0], 50, 64);

figure('Name', 'Aufgabe 4: Schrittzahl', 'Position', [100 100 1100 420]);
for a = 1:2
    T = Tab(a);  y0 = y0s{a};
    % Referenz: Gauß mit h = 0.001 (für (i) identisch mit dem Anfang der mu = 100-Referenz)
    if a == 1
        nr = round(T / h_ref) + 1;
        ts_ref = ref(3).ts(1:nr);
        Y_ref  = ref(3).Y(:, 1:nr);
    else
        [ts_ref, Y_ref] = loese(f, J, Ag, bg, cg, y0, T, round(T / h_ref));
    end

    % --- Vorhersage aus den Eigenwerten entlang der Referenz ---
    L = eigenwerte(J, ts_ref, Y_ref);
    L = sort(L, 1, 'descend', 'ComparisonMethod', 'abs');
    lam_neg = L(real(L) < 0);
    h_max = abs(x_grenz) / max(abs(lam_neg));
    N_stabil = NaN;
    for k = ks{a}
        if ~any(ausserhalb(L, T / 2^k, A4, b4, c4))
            N_stabil = 2^k;
            break
        end
    end
    fprintf('\n%s: mu = %d, y0 = (%g, %g), T = %g\n', abschnitte{a}, mu, y0, T);
    fprintf('  x(t) läuft von %.3f bis %.3f\n', Y_ref(1, 1), Y_ref(1, end));
    fprintf('  max |lambda| mit Re < 0: %.1f,  max Re(lambda): %.2f\n', max(abs(lam_neg)), max(real(L(:))));
    fprintf('  Quotient |lambda_1|/|lambda_2|: Median %.3g, max %.3g\n', ...
        median(abs(L(1, :)) ./ abs(L(2, :))), max(abs(L(1, :)) ./ abs(L(2, :))));
    fprintf('  Vorhersage RK4: h <= %.3f/%.1f = %.2e -> N >= %.0f, kleinstes stabiles N = 2^k: %d\n', ...
        abs(x_grenz), max(abs(lam_neg)), h_max, T / h_max, N_stabil);

    % --- Test: kleinstes N = 2^k mit max |x_i - x(t_i)| < tol ---
    Ns = 2.^ks{a};
    fehler = nan(2, numel(Ns));  zeit = nan(2, numel(Ns));
    for i = 1:numel(Ns)
        tic; [ts, Y] = loese(f, J, A4, b4, c4, y0, T, Ns(i)); zeit(1, i) = toc;
        fehler(1, i) = max(abs(Y(1, :) - interp1(ts_ref, Y_ref(1, :), ts, 'spline')));
        tic; [ts, Y] = loese(f, J, Ag, bg, cg, y0, T, Ns(i)); zeit(2, i) = toc;
        fehler(2, i) = max(abs(Y(1, :) - interp1(ts_ref, Y_ref(1, :), ts, 'spline')));
    end
    fprintf('  %8s %10s %12s %12s %10s %10s\n', 'N', 'h', 'Fehler RK4', 'Fehler Gauß', 't RK4', 't Gauß');
    for i = 1:numel(Ns)
        fprintf('  %8d %10.2e %12.2e %12.2e %9.4fs %9.4fs\n', Ns(i), T / Ns(i), fehler(:, i), zeit(:, i));
    end
    i4 = find(fehler(1, :) < tol, 1);  ig = find(fehler(2, :) < tol, 1);
    fprintf('  -> RK4: N = %d (%.4f s),  Gauß: N = %d (%.4f s)\n', Ns(i4), zeit(1, i4), Ns(ig), zeit(2, ig));

    subplot(1, 2, a);
    fp = min(fehler, 1e3);          % instabile Läufe (Inf) oben abschneiden
    loglog(Ns, fp(1, :), 'o-', Ns, fp(2, :), 's-', 'LineWidth', 1.3); hold on;
    yline(tol, 'k--', 'tol');
    if ~isnan(N_stabil), xline(N_stabil, 'r:', 'RK4 stabil (Vorhersage)', 'LineWidth', 1.2); end
    grid on; xlabel('N'); ylabel('max_i |x_i - x(t_i)|');
    legend('RK4', 'Gauß', 'Location', 'southwest');
    title(sprintf('%s, T = %g', abschnitte{a}, T));
end
speichere_plot('a4_schrittzahl.png');


function aussen = ausserhalb(L, h, A, b, c)
% true an den Zeitpunkten, an denen ein h*lambda_i mit Re(lambda_i) < 0 außerhalb des
% Stabilitätsgebiets liegt. Eigenwerte mit Re > 0 zählen nicht: dort wächst auch die exakte Lösung.
aussen = false(1, size(L, 2));
for j = 1:size(L, 2)
    for i = 1:size(L, 1)
        if real(L(i, j)) < 0 && abs(stabilitaetsfunktion(A, b, c, h * L(i, j))) > 1
            aussen(j) = true;
        end
    end
end
end

function hinterlegen(ts, maske)
% Zeitabschnitte mit maske = true farbig hinterlegen
d = diff([0, maske, 0]);
anfang = find(d == 1);
ende   = find(d == -1) - 1;
for r = 1:numel(anfang)
    xregion(ts(anfang(r)), ts(ende(r)), 'FaceColor', [0.95 0.75 0.55], 'FaceAlpha', 0.4);
end
end

% Fragen:
% - Das implizite Verfahren lohnt sich im langsamen Abschnitt (i): x ändert sich kaum, aber
%   |lambda_1| ~ 300 zwingt RK4 zu h <= 2.785/300 (N = 8192), Gauß reicht N = 64. Im Sprung (ii)
%   braucht man für die Genauigkeit ohnehin kleine h (beide N = 128), RK4 ist pro Schritt billiger.
% - Ein großer Steifheitsquotient ist nur dann ein Hinweis auf Steifheit, wenn er von einem großen
%   |lambda_max| kommt (h*lambda_max außerhalb des Stabilitätsgebiets). Bei mu = 1 kommen die Spitzen
%   von |lambda_min| -> 0 (det J = 0), das Problem ist dort nicht steif.
