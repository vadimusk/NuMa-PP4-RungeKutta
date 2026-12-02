function [ts, Y] = loese(f, J, A, b, c, y0, T, N)
% LOESE  N Schritte mit konstanter Schrittweite h = T/N auf [0, T].
%   ts: Zeitpunkte t_0..t_N (Zeilenvektor),  Y(:, j+1) = y_j  (Y enthält y_0, ..., y_N)

h  = T / N;
ts = (0:N) * h;
Y  = zeros(numel(y0), N + 1);
Y(:, 1) = y0;

for j = 1:N
    Y(:, j+1) = rk_schritt(f, J, A, b, c, ts(j), Y(:, j), h);
    if any(~isfinite(Y(:, j+1)))    % Überlauf (instabil): Rest als Inf markieren
        Y(:, j+2:end) = Inf;
        break
    end
end
end
