function [dU, dD, dColon_U, dColon_D, abs_rate_mg] = gi_undissolved_dissolved( ...
    U_si, D_si, U_stom, D_stom, p)
  % Modelo multicompartimental con estados NO DISUELTO (U) y DISUELTO (D) [mg]
  % U_stom, D_stom : cantidades en estómago [mg]
  % U_si, D_si     : vectores (N x 1) en N compartimentos de intestino delgado [mg]
  % p.Ks           : vaciado gástrico [1/h]
  % p.Kt           : tránsito entre compartimentos SI [1/h]
  % p.Ka           : absorción desde fracción disuelta [1/h]
  % p.k_diss_s     : tasa de disolución gástrica [1/h]
  % p.k_diss_si    : tasa de disolución intestinal [1/h]
  % p.Cs_s         : solubilidad en estómago [mg/mL]
  % p.Cs_si        : solubilidad en intestino delgado [mg/mL]
  % p.Vs           : volumen gástrico [mL]
  % p.Vn           : vector (N x 1) de volúmenes intestinales [mL]
  N = length(U_si);
  dU = zeros(N, 1);
  dD = zeros(N, 1);

  % Disolución en estómago
  Cs_s = max(p.Cs_s, eps);
  diss_s = p.k_diss_s * max(0, 1 - (D_stom / p.Vs) / Cs_s) * U_stom;

  dU_stom = -p.Ks * U_stom - diss_s;
  dD_stom = -p.Ks * D_stom + diss_s;

  % Entradas desde estómago al compartimento 1
  in_U1 = p.Ks * U_stom;
  in_D1 = p.Ks * D_stom;

  abs_rate_mg = 0;
  for n = 1:N
    Cs_n = max(p.Cs_si, eps);
    diss_n = p.k_diss_si * max(0, 1 - (D_si(n) / p.Vn(n)) / Cs_n) * U_si(n);
    abs_n  = p.Ka * D_si(n);
    abs_rate_mg = abs_rate_mg + abs_n;

    if n == 1
      prev_U = in_U1;
      prev_D = in_D1;
    else
      prev_U = p.Kt * U_si(n - 1);
      prev_D = p.Kt * D_si(n - 1);
    end

    dU(n) = prev_U - p.Kt * U_si(n) - diss_n;
    dD(n) = prev_D - (p.Kt + p.Ka) * D_si(n) + diss_n;
  end

  dColon_U = p.Kt * U_si(N);
  dColon_D = p.Kt * D_si(N);

  % Devolver también derivadas estomacales en las dos primeras salidas si se requiere
  % (se pasan como campos auxiliares en estructura o en el script de experimento)
  assignin('caller', 'dU_stom_out', dU_stom);
  assignin('caller', 'dD_stom_out', dD_stom);
end
