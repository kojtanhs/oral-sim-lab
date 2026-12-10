function dA_sys = pk_systemic_multicomp(A_sys, abs_rate, pk)
  % Dinámica sistémica abierta de 1, 2 o 3 compartimentos (en mg)
  % abs_rate : flujo de masa absorbida hacia el sistema [mg/h]
  % pk.n_comp: 1, 2 o 3
  % pk.V1    : volumen del compartimento central [L]
  % pk.k10   : constante de eliminación desde central [1/h]
  % pk.k12, pk.k21, pk.k13, pk.k31 : microconstantes [1/h]
  n = pk.n_comp;
  dA_sys = zeros(n, 1);

  if n == 1
    dA_sys(1) = abs_rate - pk.k10 * A_sys(1);

  elseif n == 2
    dA_sys(1) = abs_rate - (pk.k10 + pk.k12) * A_sys(1) + pk.k21 * A_sys(2);
    dA_sys(2) = pk.k12 * A_sys(1) - pk.k21 * A_sys(2);

  elseif n == 3
    dA_sys(1) = abs_rate - (pk.k10 + pk.k12 + pk.k13) * A_sys(1) ...
                + pk.k21 * A_sys(2) + pk.k31 * A_sys(3);
    dA_sys(2) = pk.k12 * A_sys(1) - pk.k21 * A_sys(2);
    dA_sys(3) = pk.k13 * A_sys(1) - pk.k31 * A_sys(3);

  else
    error('pk.n_comp debe ser 1, 2 o 3.');
  end
end
