function dydt = transit_compartmental_ge_ode(~, y, N, T_si, Ks)
  % Modelo CAT con estómago acoplado:
  % y(1): Estómago | y(2..N+1): N compartimentos SI | y(N+2): Colon
  Kt = N / T_si;
  dydt = zeros(N + 2, 1);
  dydt(1) = -Ks * y(1);
  dydt(2) =  Ks * y(1) - Kt * y(2);
  if N > 1
    dydt(3:N+1) = Kt * (y(2:N) - y(3:N+1));
  end
  dydt(N + 2) = Kt * y(N + 1);
end
