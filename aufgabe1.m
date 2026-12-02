%% Programmierprojekt 4 – Aufgabe 1: Explizite Verfahren
% Numerische Mathematik für Elektrotechnik, WS 2026/27
%
%  Testgleichung y' = lambda*y, y(0) = 1, lambda = -4, T = 1 (Bsp. 4.11).
%  Fehler bei t = 1 für h = 2^-1, ..., 2^-10 und gemessene Ordnung q.

clear; close all; clc;

lambda = -4;  T = 1;  y0 = 1;
f = @(t, y) lambda * y;
J = @(t, y) lambda;
y_exakt = exp(lambda * T);

verfahren = {'euler_explizit', 'heun', 'rk4'};
namen     = {'Euler explizit', 'Heun', 'RK4'};
q_theorie = [1 2 4];

Ns = 2.^(1:10);
hs = T ./ Ns;
fehler = zeros(numel(verfahren), numel(Ns));
for m = 1:numel(verfahren)
    [A, b, c] = tableau(verfahren{m});
    for i = 1:numel(Ns)
        [~, Y] = loese(f, J, A, b, c, y0, T, Ns(i));
        fehler(m, i) = abs(Y(end) - y_exakt);
    end
end

% Lokale Ordnung zwischen h und h/2
fprintf('Fehler bei t = 1 und lokale Ordnung log2(e(h)/e(h/2)):\n');
fprintf('%8s %8s', 'h', 'h*lam');
fprintf('%22s', namen{:});
fprintf('\n');
for i = 1:numel(Ns)
    fprintf('%8s %8.3f', sprintf('2^-%d', i), hs(i)*lambda);
    for m = 1:numel(verfahren)
        if i < numel(Ns)
            fprintf('   %9.2e  (q=%5.2f)', fehler(m, i), ordnung(hs(i:i+1), fehler(m, i:i+1)));
        else
            fprintf('   %9.2e           ', fehler(m, i));
        end
    end
    fprintf('\n');
end

% Ausgleichsgerade über alle h und nur über die kleinen h (h <= 2^-4)
fprintf('\nGemessene Ordnung (Ausgleichsgerade):\n');
for m = 1:numel(verfahren)
    fprintf('  %-15s alle h: %5.2f   h <= 2^-4: %5.2f   Theorie: %d\n', namen{m}, ...
        ordnung(hs, fehler(m, :)), ordnung(hs(4:end), fehler(m, 4:end)), q_theorie(m));
end

figure('Name', 'Aufgabe 1', 'Position', [100 100 650 480]);
farben = lines(numel(verfahren));
for m = 1:numel(verfahren)
    loglog(hs, fehler(m, :), 'o-', 'Color', farben(m, :), 'LineWidth', 1.3); hold on;
end
for m = 1:numel(verfahren)   % Referenzgeraden C*h^q durch den Fehler bei h = 2^-6
    loglog(hs, fehler(m, 6) * (hs / hs(6)).^q_theorie(m), '--', 'Color', farben(m, :));
end
grid on; xlabel('h'); ylabel('|y_N - y(1)|');
legend([namen, {'h^1', 'h^2', 'h^4'}], 'Location', 'southeast');
title('Testgleichung \lambda = -4: explizite Verfahren');
speichere_plot('a1_explizit_konvergenz.png');

% Frage: Für welche h entspricht die gemessene Ordnung der Konsistenzordnung?
% Erst für kleine h (hier etwa h <= 2^-4, |h*lambda| <= 0.25). Bei h = 1/2 liegt h*lambda = -2 auf dem
% Rand des Stabilitätsgebiets von Euler und Heun (R(-2) = -1 bzw. +1), der Fehler ist ~1 und die
% Steigung sagt nichts aus. Rundungsfehler stören bis h = 2^-10 noch nicht.
