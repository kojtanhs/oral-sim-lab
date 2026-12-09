function Y = transit_dispersion_ana(t, L, v, alpha_min)
  % Solución analítica de advección-dispersión estabilizada contra overflow
  Y = zeros(size(t));
  idx = t > 0;
  tp = t(idx);
  a = L ./ sqrt(4 * alpha_min * tp);
  b = sqrt((v^2 * tp) / (4 * alpha_min));
  term1 = erfc(a - b);
  term2 = exp(-(a - b).^2) .* erfcx(a + b);
  Y(idx) = 50 * (term1 + term2);
end
