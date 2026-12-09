function dydt = transit_compartmental_ode(~, y, N, T_si)
  % Campo vectorial lineal: estados 1..N (intestino delgado), estado N+1 (colon)
  Kt = N / T_si;
  dydt = zeros(N + 1, 1);
  dydt(1) = -Kt * y(1);
  if N > 1
    dydt(2:N) = Kt * (y(1:N-1) - y(2:N));
  end
  dydt(N + 1) = Kt * y(N);
end
