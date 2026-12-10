function [dD_si, dE_si, dColon_D, abs_sys_mg, met_gut_mg] = gi_enterocyte_efflux_met( ...
    D_si, E_si, in_D1, p)
  % Dinámica intestinal con compartimento de enterocito, eflujo saturable y metabolismo
  % D_si, E_si : vectores (N x 1) de masa disuelta luminal y en enterocito [mg]
  % in_D1      : flujo de entrada de fármaco disuelto al comp. 1 (desde estómago) [mg/h]
  % p.Kt       : tránsito luminal entre compartimentos [1/h]
  % p.k_abs    : tasa de captación lumen -> enterocito [1/h]
  % p.k_bas    : tasa de transferencia basolateral enterocito -> sistémico [1/h]
  % p.k_met    : tasa de metabolismo intestinal en enterocito [1/h]
  % p.Vmax_eff : vector (N x 1) de capacidad máxima de eflujo [mg/h]
  % p.Km_eff   : constante de saturación de eflujo [mg/mL]
  % p.Ve       : volumen de enterocitos por compartimento [mL]
  N = length(D_si);
  dD_si = zeros(N, 1);
  dE_si = zeros(N, 1);

  abs_sys_mg = 0;
  met_gut_mg = 0;

  for n = 1:N
    if n == 1
      prev_D = in_D1;
    else
      prev_D = p.Kt * D_si(n - 1);
    end

    Ce_n = max(E_si(n), 0) / p.Ve(n); % [mg/mL]
    if p.Vmax_eff(n) > 0
      % Tasa efectiva de eflujo [1/h] aplicada a E_si(n)
      k_eff_n = (p.Vmax_eff(n) / p.Ve(n)) / (p.Km_eff + Ce_n);
    else
      k_eff_n = 0;
    end

    j_abs = p.k_abs * D_si(n);
    j_eff = k_eff_n * E_si(n);
    j_met = p.k_met * E_si(n);
    j_bas = p.k_bas * E_si(n);

    dD_si(n) = prev_D - p.Kt * D_si(n) - j_abs + j_eff;
    dE_si(n) = j_abs - (j_eff + j_met + j_bas);

    abs_sys_mg = abs_sys_mg + j_bas;
    met_gut_mg = met_gut_mg + j_met;
  end

  dColon_D = p.Kt * D_si(N);
end
