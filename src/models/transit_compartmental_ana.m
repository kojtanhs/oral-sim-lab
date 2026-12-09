function Y = transit_compartmental_ana(t, N, T_si)
  % Solución analítica acumulada (% de dosis en colon) para N compartimentos
  tau = (N / T_si) * t;
  suma = zeros(size(t));
  for n = 1:N
    suma = suma + (tau.^(n - 1)) / factorial(n - 1);
  end
  Y = 100 * (1 - suma .* exp(-tau));
end
