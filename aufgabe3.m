%% Programmierprojekt 4 – Aufgabe 3: Stabilitätsgebiete und Steifheit
% Teil 1: gemessene Stabilitätsgebiete {z : |R(z)| <= 1} aller sechs Verfahren auf [-5,3] x [-4,4]i
% Teil 2: Prothero-Robinson y' = lambda (y - cos t) - sin t, y(0) = 1 (exakt: y = cos t), T = 10

clear; close all; clc;

verfahren = {'euler_explizit', 'heun', 'rk4', 'euler_implizit', 'crank_nicolson', 'gauss'};
namen     = {'Euler explizit', 'Heun', 'RK4', 'Euler implizit', 'Crank-Nicolson', 'Gauß'};

%% Teil 1: Stabilitätsgebiete
re = linspace(-5, 3, 161);
im = linspace(-4, 4, 161);
[RE, IM] = meshgrid(re, im);
Z = RE + 1i*IM;
absR = zeros([size(Z), 6]);
% An den Polstellen von R (z = 1 bei Euler implizit, z = 2 bei Crank-Nicolson) haben die
% Stufengleichungen keine Lösung -> fsolve konvergiert dort nicht (|R| = Inf, ohnehin instabil).
warning('off', 'rk_schritt:konvergenz');
for m = 1:6
    [A, b, c] = tableau(verfahren{m});
    Rm = zeros(size(Z));
    for p = 1:numel(Z)
        Rm(p) = stabilitaetsfunktion(A, b, c, Z(p));
    end
    absR(:, :, m) = abs(Rm);
end
warning('on', 'rk_schritt:konvergenz');

% Stabilitätsintervall auf der negativen reellen Achse (für die Wahl von h)
x = linspace(-5, 0, 5001);
fprintf('Stabilitätsintervall auf der reellen Achse (gemessen auf [-5, 0]):\n');
for m = 1:6
    [A, b, c] = tableau(verfahren{m});
    Rx = arrayfun(@(z) abs(stabilitaetsfunktion(A, b, c, z)), x);
    letzter = find(Rx > 1 + 1e-12, 1, 'last');
    if isempty(letzter)
        fprintf('  %-15s ganz [-5, 0] (A-stabil?)   |R(-5)| = %.3f\n', namen{m}, Rx(1));
    else
        fprintf('  %-15s [%.3f, 0]\n', namen{m}, x(letzter + 1));
    end
end

%% Wahl der Experimente (vorab mit den Stabilitätsgebieten begründet)
T = 10;
% (a) Instabilität: Euler explizit, lambda = -50, h = 0.05 -> z = -2.5 außerhalb (Kreis um -1, Radius 1)
%     zum Vergleich h = 0.025 -> z = -1.25 innerhalb
% (b) Steifheit: lambda = -300, h = 0.01 -> z = -3: RK4 instabil (Intervall [-2.785, 0]),
%     Gauß A-stabil -> genau, obwohl h = 0.01 für cos(t) eigentlich klein genug ist
% (c) Genauigkeit: Euler explizit, h = 0.01, lambda = -1, -10, -100, -200 -> z = -0.01 ... -2,
%     alle im Stabilitätsgebiet -> Fehler <= T*h/2 = 0.05 unabhängig von lambda
fall_a = struct('lambda', -50,  'h', [0.05 0.025]);
fall_b = struct('lambda', -300, 'h', 0.01);
fall_c = struct('lambda', [-1 -10 -100 -200], 'h', 0.01);

[Ae, be, ce] = tableau('euler_explizit');
[A4, b4, c4] = tableau('rk4');
[Ag, bg, cg] = tableau('gauss');
fprintf('\nVorhersage mit |R(z)|, z = h*lambda:\n');
for h = fall_a.h
    z = h * fall_a.lambda;
    fprintf('  (a) Euler expl., lambda = %5g, h = %5.3f: z = %6.2f, |R| = %.3f\n', ...
        fall_a.lambda, h, z, abs(stabilitaetsfunktion(Ae, be, ce, z)));
end
z = fall_b.h * fall_b.lambda;
fprintf('  (b) RK4,         lambda = %5g, h = %5.3f: z = %6.2f, |R| = %.3f\n', ...
    fall_b.lambda, fall_b.h, z, abs(stabilitaetsfunktion(A4, b4, c4, z)));
fprintf('  (b) Gauß,        lambda = %5g, h = %5.3f: z = %6.2f, |R| = %.3f\n', ...
    fall_b.lambda, fall_b.h, z, abs(stabilitaetsfunktion(Ag, bg, cg, z)));
for lam = fall_c.lambda
    z = fall_c.h * lam;
    fprintf('  (c) Euler expl., lambda = %5g, h = %5.3f: z = %6.2f, |R| = %.3f\n', ...
        lam, fall_c.h, z, abs(stabilitaetsfunktion(Ae, be, ce, z)));
end

% Plot Stabilitätsgebiete, gewählte z eingezeichnet
figure('Name', 'Aufgabe 3: Stabilitätsgebiete', 'Position', [100 100 1150 720]);
for m = 1:6
    ax = subplot(2, 3, m);
    imagesc(re, im, double(absR(:, :, m) <= 1)); hold on;
    set(ax, 'YDir', 'normal'); colormap(ax, [1 1 1; 0.70 0.82 0.95]); clim([0 1]);
    contour(RE, IM, absR(:, :, m), [1 1], 'Color', [0 0.3 0.6], 'LineWidth', 1.2);
    xline(0, 'k'); yline(0, 'k');
    axis equal; axis([-5 3 -4 4]);
    xlabel('Re z'); ylabel('Im z'); title(namen{m});
end
subplot(2, 3, 1);
plot(fall_a.h(1) * fall_a.lambda, 0, 'rx', 'MarkerSize', 10, 'LineWidth', 2);
plot(fall_a.h(2) * fall_a.lambda, 0, 'go', 'MarkerSize', 7, 'LineWidth', 1.5);
plot(fall_c.h * fall_c.lambda, zeros(1, 4), 'k.', 'MarkerSize', 14);
subplot(2, 3, 3);
plot(fall_b.h * fall_b.lambda, 0, 'rx', 'MarkerSize', 10, 'LineWidth', 2);
subplot(2, 3, 6);
plot(fall_b.h * fall_b.lambda, 0, 'go', 'MarkerSize', 7, 'LineWidth', 1.5);
speichere_plot('a3_stabilitaetsgebiete.png');

%% Teil 2: Prothero-Robinson, Fehlerplots
figure('Name', 'Aufgabe 3: Prothero-Robinson', 'Position', [100 100 1350 420]);

% (a) Instabilität
subplot(1, 3, 1);
for h = fall_a.h
    lam = fall_a.lambda;
    f = @(t, y) lam * (y - cos(t)) - sin(t);
    J = @(t, y) lam;
    [ts, Y] = loese(f, J, Ae, be, ce, 1, T, round(T / h));
    semilogy(ts, abs(Y - cos(ts)), 'LineWidth', 1.2); hold on;
    fprintf('\n(a) Euler expl. lambda = %g, h = %g: Fehler bei t = 10: %.2e', lam, h, abs(Y(end) - cos(T)));
end
grid on; xlabel('t'); ylabel('|y_j - cos t_j|');
legend('h = 0.05, z = -2.5', 'h = 0.025, z = -1.25', 'Location', 'northwest');
title('(a) Instabilität: Euler explizit, \lambda = -50');

% (b) Steifheit
subplot(1, 3, 2);
lam = fall_b.lambda;  h = fall_b.h;
f = @(t, y) lam * (y - cos(t)) - sin(t);
J = @(t, y) lam;
[ts, Y4] = loese(f, J, A4, b4, c4, 1, T, round(T / h));
[~,  Yg] = loese(f, J, Ag, bg, cg, 1, T, round(T / h));
% Vergleich: RK4 mit demselben h bei lambda = -1 (nicht steif)
f1 = @(t, y) -1 * (y - cos(t)) - sin(t);
[~,  Y1] = loese(f1, @(t, y) -1, A4, b4, c4, 1, T, round(T / h));
semilogy(ts, abs(Y4 - cos(ts)), ts, abs(Yg - cos(ts)), ts, abs(Y1 - cos(ts)), 'LineWidth', 1.2);
grid on; xlabel('t'); ylabel('|y_j - cos t_j|');
legend('RK4, \lambda = -300', 'Gauß, \lambda = -300', 'RK4, \lambda = -1', 'Location', 'east');
title('(b) Steifheit: h = 0.01');
fprintf('\n(b) h = 0.01: max Fehler RK4 (lambda=-300) %.2e, Gauß (lambda=-300) %.2e, RK4 (lambda=-1) %.2e', ...
    max(abs(Y4 - cos(ts))), max(abs(Yg - cos(ts))), max(abs(Y1 - cos(ts))));

% (c) Genauigkeit unabhängig von lambda
subplot(1, 3, 3);
h = fall_c.h;
for lam = fall_c.lambda
    f = @(t, y) lam * (y - cos(t)) - sin(t);
    J = @(t, y) lam;
    [ts, Y] = loese(f, J, Ae, be, ce, 1, T, round(T / h));
    semilogy(ts(2:end), abs(Y(2:end) - cos(ts(2:end))), 'LineWidth', 1.2); hold on;
    fprintf('\n(c) Euler expl. lambda = %5g, h = %g: max Fehler %.2e  (T*h/2 = %.2e)', ...
        lam, h, max(abs(Y - cos(ts))), T*h/2);
end
yline(T*h/2, 'k--', 'T h/2', 'LineWidth', 1.2);
grid on; xlabel('t'); ylabel('|y_j - cos t_j|');
legend('\lambda = -1', '\lambda = -10', '\lambda = -100', '\lambda = -200', 'Location', 'southeast');
title('(c) Euler explizit, h = 0.01');
fprintf('\n');
speichere_plot('a3_prothero_robinson.png');

% Frage: Welche Verfahren eignen sich für steife Probleme, und warum?
% Die A-stabilen impliziten Verfahren (Euler implizit, Crank-Nicolson, Gauß): Ihr Stabilitätsgebiet
% enthält die ganze linke Halbebene, h wird nur durch die Genauigkeit begrenzt. Bei expliziten
% RK-Verfahren ist R ein Polynom, das Stabilitätsgebiet beschränkt -> h <= const/|lambda|.
% Euler implizit dämpft schnelle Anteile stark (R -> 0 für z -> -inf), bei CN und Gauß gilt |R| -> 1.
