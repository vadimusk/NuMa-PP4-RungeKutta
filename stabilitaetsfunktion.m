function R = stabilitaetsfunktion(A, b, c, z)
% STABILITAETSFUNKTION  R(z) gemessen: ein Schritt für y' = lambda*y, y_0 = 1, mit h = 1 und lambda = z
% (also h*lambda = z). Dann ist y_1 = R(z) * y_0 = R(z).

R = rk_schritt(@(t, y) z * y, @(t, y) z, A, b, c, 0, 1, 1);
end
