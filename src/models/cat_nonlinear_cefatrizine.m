function [R, ka_pas_vec, ka_sat_vec] = cat_nonlinear_cefatrizine(y, p)
  % Matriz de tasas de transferencia R(y) tal que dy/dt = R(y) * y
  % Estados (12, en % de dosis, suma exacta = 100%):
  %   1      : Estómago (Y_s)
  %   2..8   : 7 compartimentos de intestino delgado (Y_1..Y_7)
  %   9      : Colon (Y_c)
  %   10     : Degradado luminal (Y_deg)
  %   11     : Plasma (Y_p)
  %   12     : Eliminado (Y_el)
  N = 7;
  R = zeros(12, 12);

  ka_pas_vec = p.Ka_pas * ones(N, 1);
  ka_sat_vec = zeros(N, 1);

  % Estómago -> Compartimento 1
  R(2, 1) =  p.Ks;
  R(1, 1) = -p.Ks;

  for n = 1:N
    idx = n + 1; % índice del estado Y_n
    % Concentración luminal C_n [mg/mL] (con proteccion contra y < 0 en solvers explícitos)
    Cn = max(y(idx), 0) * (p.Dose / 100) / p.Vn(n);

    % Tasa de absorción saturable [1/h] (solo compartimentos con transportador)
    if p.Vmax(n) > 0
      ka_sat_vec(n) = (p.Vmax(n) / p.Vn(n)) / (p.Km + Cn);
    end

    ka_tot = ka_pas_vec(n) + ka_sat_vec(n);
    kd_n   = p.Kd(n);

    % Flujos salientes desde el compartimento n
    if n < N
      R(idx + 1, idx) = p.Kt;   % Tránsito al siguiente compartimento
    else
      R(9, idx)       = p.Kt;   % Salida al colon
    end
    R(10, idx) = kd_n;          % Degradación luminal
    R(11, idx) = ka_tot;        % Absorción total hacia plasma

    % Balance en diagonal (suma de cada columna = 0)
    R(idx, idx) = -(p.Kt + kd_n + ka_tot);
  end

  % Eliminación sistémica: Plasma -> Eliminado
  R(12, 11) =  p.ke;
  R(11, 11) = -p.ke;
end
