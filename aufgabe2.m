%% Programmierprojekt 4 – Aufgabe 2: Implizite Verfahren
% Wie Aufgabe 1, jetzt für alle sechs Verfahren. Die impliziten Stufengleichungen
% löst rk_schritt mit fsolve.

clear; close all; clc;

lambda = -4;  T = 1;  y0 = 1;
f = @(t, y) lambda * y;
J = @(t, y) lambda;
y_exakt = exp(lambda * T);

verfahren = {'euler_explizit', 'heun', 'rk4', 'euler_implizit', 'crank_nicolson', 'gauss'};
namen     = {'Euler explizit', 'Heun', 'RK4', 'Euler implizit', 'Crank-Nicolson', 'Gauß'};
q_theorie = [1 2 4 1 2 4];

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

fprintf('Fehler bei t = 1:\n%8s', 'h');
fprintf('%16s', namen{:});
fprintf('\n');
for i = 1:numel(Ns)
    fprintf('%8s', sprintf('2^-%d', i));
    fprintf('%16.2e', fehler(:, i));
    fprintf('\n');
end

fprintf('\nLokale Ordnung log2(e(h)/e(h/2)):\n%8s', 'h');
fprintf('%16s', namen{:});
fprintf('\n');
for i = 1:numel(Ns)-1
    fprintf('%8s', sprintf('2^-%d', i));
    for m = 1:numel(verfahren)
        fprintf('%16.2f', ordnung(hs(i:i+1), fehler(m, i:i+1)));
    end
    fprintf('\n');
end

fprintf('\nGemessene Ordnung (Ausgleichsgerade):\n');
for m = 1:numel(verfahren)
    fprintf('  %-15s alle h: %5.2f   h <= 2^-4: %5.2f   Theorie: %d\n', namen{m}, ...
        ordnung(hs, fehler(m, :)), ordnung(hs(4:end), fehler(m, 4:end)), q_theorie(m));
end

figure('Name', 'Aufgabe 2', 'Position', [100 100 700 520]);
stil = {'o-', 's-', 'd-', 'o--', 's--', 'd--'};
farben = lines(3);
for m = 1:numel(verfahren)
    loglog(hs, fehler(m, :), stil{m}, 'Color', farben(mod(m-1, 3) + 1, :), 'LineWidth', 1.3);
    hold on;
end
loglog(hs, 0.5 * hs, 'k:', hs, 0.5 * hs.^2, 'k-.', hs, 0.05 * hs.^4, 'k--');
grid on; xlabel('h'); ylabel('|y_N - y(1)|');
legend([namen, {'h^1', 'h^2', 'h^4'}], 'Location', 'southeast', 'NumColumns', 2);
title('Testgleichung \lambda = -4: alle Verfahren');
speichere_plot('a2_alle_konvergenz.png');
