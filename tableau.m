function [A, b, c] = tableau(name)
% TABLEAU  Butcher-Tableau (A, b, c) eines Runge-Kutta-Verfahrens (Bsp. 4.16, Bem. 4.18).
%   name: 'euler_explizit', 'heun', 'rk4', 'euler_implizit', 'crank_nicolson', 'gauss'

switch name
    case 'euler_explizit'
        A = 0;
        b = 1;
        c = 0;
    case 'heun'             % explizite Trapezregel
        A = [0 0; 1 0];
        b = [1/2; 1/2];
        c = [0; 1];
    case 'rk4'              % klassisches Runge-Kutta-Verfahren
        A = [0   0   0 0;
             1/2 0   0 0;
             0   1/2 0 0;
             0   0   1 0];
        b = [1; 2; 2; 1] / 6;
        c = [0; 1/2; 1/2; 1];
    case 'euler_implizit'
        A = 1;
        b = 1;
        c = 1;
    case 'crank_nicolson'   % implizite Trapezregel
        A = [0 0; 1/2 1/2];
        b = [1/2; 1/2];
        c = [0; 1];
    case 'gauss'            % 2-stufiges Gauß-Legendre-Verfahren, Ordnung 4
        r = sqrt(3) / 6;
        A = [1/4,     1/4 - r;
             1/4 + r, 1/4];
        b = [1/2; 1/2];
        c = [1/2 - r; 1/2 + r];
    otherwise
        error('Unbekanntes Verfahren: %s', name);
end
end
