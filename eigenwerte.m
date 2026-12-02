function L = eigenwerte(J, ts, Y)
% EIGENWERTE  Eigenwerte der Jacobi-Matrix J_f(t_j, y_j) für alle Zeitpunkte.
%   L(:, j) = Eigenwerte zum Zeitpunkt ts(j)

n = size(Y, 1);
L = zeros(n, numel(ts));
for j = 1:numel(ts)
    L(:, j) = eig(J(ts(j), Y(:, j)));
end
end
