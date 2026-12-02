function q = ordnung(hs, fehler)
% ORDNUNG  Gemessene Ordnung q: Steigung der Ausgleichsgeraden im doppelt-logarithmischen Plot,
% d. h. fehler ~ C * h^q  <=>  log(fehler) = log(C) + q * log(h).

p = polyfit(log(hs), log(fehler), 1);
q = p(1);
end
