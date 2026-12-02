function y_neu = rk_schritt(f, J, A, b, c, t, y, h)
% RK_SCHRITT  Ein Schritt des Runge-Kutta-Verfahrens (A, b, c) nach Formel (RK):
%   k_i   = f(t + c_i h, y + h * sum_n a_in k_n),   i = 1..s
%   y_neu = y + h * sum_i b_i k_i
% Explizit (a_in = 0 für n >= i): Stufen nacheinander ausrechnen.
% Implizit: Stufengleichungen G(k) = 0 mit fsolve lösen (Jacobi-Matrix wird übergeben).

persistent optionen
if isempty(optionen)
    optionen = optimoptions('fsolve', 'Display', 'off', 'SpecifyObjectiveGradient', true, ...
        'FunctionTolerance', 1e-14, 'StepTolerance', 1e-14, 'OptimalityTolerance', 1e-14);
end

s = numel(b);
n = numel(y);
K = zeros(n, s);            % Spalte i = Stufe k_i

if all(A(triu(true(s))) == 0)
    % explizit
    for i = 1:s
        K(:, i) = f(t + c(i)*h, y + h * K(:, 1:i-1) * A(i, 1:i-1).');
    end
else
    % implizit: alle Stufen untereinander in einem Vektor k = [k_1; ...; k_s]
    k0 = repmat(f(t, y), s, 1);         % Startwert k_i = f(t_j, y_j)
    [k, G] = fsolve(@(k) stufengleichungen(k, f, J, A, c, t, y, h), k0, optionen);
    % Konvergenz über das Residuum prüfen. (Der exitflag ist bei den engen Toleranzen
    % oft -3, obwohl |G| schon auf Rundungsniveau ~1e-14 ist.)
    if norm(G) > 1e-8 * max(1, norm(k))
        warning('rk_schritt:konvergenz', 'fsolve nicht konvergiert (t = %g, h = %g, |G| = %.1e)', ...
            t, h, norm(G));
    end
    K = reshape(k, n, s);
end

y_neu = y + h * K * b(:);
end


function [G, DG] = stufengleichungen(k, f, J, A, c, t, y, h)
% G_i(k) = k_i - f(t + c_i h, y + h sum_n a_in k_n)
% dG_i/dk_n = delta_in * I - h a_in J_f(t + c_i h, y + h sum_m a_im k_m)
s = numel(c);
n = numel(y);
K = reshape(k, n, s);
G  = zeros(n*s, 1);
DG = eye(n*s);
for i = 1:s
    zeile = (i-1)*n + (1:n);
    Yi = y + h * K * A(i, :).';
    G(zeile) = K(:, i) - f(t + c(i)*h, Yi);
    Ji = J(t + c(i)*h, Yi);
    for m = 1:s
        spalte = (m-1)*n + (1:n);
        DG(zeile, spalte) = DG(zeile, spalte) - h * A(i, m) * Ji;
    end
end
end
