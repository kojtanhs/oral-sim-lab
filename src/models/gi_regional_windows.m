function [dYs, dY_si, dColon, abs_rate_pct] = gi_regional_windows(Ys, Y_si, Ks, Kt, Ka_vec)
  % Tránsito GI con vector regional de absorción Ka_vec (N x 1) [1/h]
  % Permite representar ventanas de absorción discontinuas o heterogeneidad zonal
  N = length(Y_si);
  dY_si = zeros(N, 1);

  dYs = -Ks * Ys;
  in_stom = Ks * Ys;

  abs_rate_pct = 0;
  for n = 1:N
    ka_n = Ka_vec(n);
    abs_rate_pct = abs_rate_pct + ka_n * Y_si(n);
    if n == 1
      prev_in = in_stom;
    else
      prev_in = Kt * Y_si(n - 1);
    end
    dY_si(n) = prev_in - (Kt + ka_n) * Y_si(n);
  end

  dColon = Kt * Y_si(N);
end
