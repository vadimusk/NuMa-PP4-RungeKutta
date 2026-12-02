%% Programmierprojekt 4 – Aufgabe 5: Benchmark, Fall D
% Prothero-Robinson y' = lambda (y - cos t) - sin t, lambda = -1e4, y(0) = 1, T = 10, tol = 1e-8.
% Exakte Lösung y = cos t (y0 = 1, kein schneller Anteil).
%
% Für jedes Verfahren das kleinste N mit max_j |y_j - y(t_j)| < tol suchen (h <= 1, also N >= 10).
% Die Laufzeit wächst linear mit N, das kleinste N ist also auch das schnellste.
% Suche: N ab 10 verdoppeln, bis tol erreicht ist, dann Bisektion zwischen N/2 und N (auf 1 % genau).
% Annahme dabei: Der Fehler fällt in diesem Bereich monoton mit N.

clear; close all; clc;
warning('off', 'backtrace');

lambda = -1e4;  y0 = 1;  T = 10;  tol = 1e-8;
f = @(t, y) lambda * (y - cos(t)) - sin(t);
J = @(t, y) lambda;
y_exakt = @(t) cos(t) + (y0 - 1) * exp(lambda * t);

verfahren = {'euler_explizit', 'heun', 'rk4', 'euler_implizit', 'crank_nicolson', 'gauss'};
namen     = {'Euler explizit', 'Heun', 'RK4', 'Euler implizit', 'Crank-Nicolson', 'Gauß'};

N_best = nan(1, 6);  fehler = nan(1, 6);  zeit = nan(1, 6);
for m = 1:6
    [A, b, c] = tableau(verfahren{m});
    maxfehler = @(N) max_fehler(f, J, A, b, c, y0, T, N, y_exakt);

    % 1) verdoppeln
    N = 10;
    e = maxfehler(N);
    while e >= tol && N < 2e6
        N = 2 * N;
        e = maxfehler(N);
    end
    % 2) Bisektion
    if N > 10
        lo = N / 2;  hi = N;  e_hi = e;
        while hi - lo > max(1, 0.01 * hi)
            mitte = round((lo + hi) / 2);
            e_mitte = maxfehler(mitte);
            if e_mitte < tol
                hi = mitte;  e_hi = e_mitte;
            else
                lo = mitte;
            end
        end
        N = hi;  e = e_hi;
    end
    N_best(m) = N;  fehler(m) = e;

    % 3) Laufzeit ohne Plots: bester von 3 Läufen (bei langen Läufen reicht einer)
    zeit(m) = Inf;
    for r = 1:3
        tic;
        loese(f, J, A, b, c, y0, T, N);
        zeit(m) = min(zeit(m), toc);
        if zeit(m) > 2, break; end
    end
    fprintf('%-15s fertig: N = %d, Fehler %.2e, %.3f s\n', namen{m}, N, e, zeit(m));
end

[~, rang] = sort(zeit);
fprintf('\nFall D: Prothero-Robinson, lambda = %g, y0 = %g, T = %g, tol = %g\n', lambda, y0, T, tol);
fprintf('%5s %-16s %8s %10s %10s %10s %14s\n', 'Platz', 'Verfahren', 'N', 'h', 'Fehler', 'Zeit [s]', 'Zeit/Schritt');
for p = 1:6
    m = rang(p);
    fprintf('%5d %-16s %8d %10.2e %10.2e %10.4f %11.1f us\n', p, namen{m}, N_best(m), T / N_best(m), ...
        fehler(m), zeit(m), 1e6 * zeit(m) / N_best(m));
end
fprintf('\nTop 3: 1. %s, 2. %s, 3. %s\n', namen{rang(1)}, namen{rang(2)}, namen{rang(3)});

figure('Name', 'Aufgabe 5', 'Position', [100 100 1100 420]);
subplot(1, 2, 1);
bar(N_best(rang));
set(gca, 'XTickLabel', namen(rang), 'YScale', 'log');
grid on; ylabel('kleinstes N'); title('Schritte für tol = 10^{-8}');
subplot(1, 2, 2);
bar(zeit(rang));
set(gca, 'XTickLabel', namen(rang), 'YScale', 'log');
grid on; ylabel('Laufzeit [s]'); title('Laufzeit (Fall D)');
speichere_plot('a5_benchmark.png');


function e = max_fehler(f, J, A, b, c, y0, T, N, y_exakt)
% Maximum des Fehlers über alle Gitterpunkte
[ts, Y] = loese(f, J, A, b, c, y0, T, N);
e = max(abs(Y - y_exakt(ts)));
end

% Ergebnis (R2026a): 1. Crank-Nicolson (N = 290), 2. Euler explizit (N = 71040), 3. Gauß (N = 2200),
% dann RK4, Heun, Euler implizit. Ein fsolve-Schritt kostet ~30-40 us, ein expliziter ~1-2 us.
% CN: R(z) -> -1, die lokalen Fehler wechseln das Vorzeichen und heben sich auf (e_N = sum R^(N-1-j) tau_j).
% Gauß: R(z) -> +1, die lokalen Fehler summieren sich, daher viel mehr Schritte trotz Ordnung 4.
