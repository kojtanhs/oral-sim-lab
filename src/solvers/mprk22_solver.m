function [t_out, Y_out] = mprk22_solver(rate_matrix_fn, t_span, y0, dt)
  % Modified Patankar-Runge-Kutta de orden 2 (alpha = 1)
  % Propiedades:
  %   - Orden 2 en tiempo O(dt^2)
  %   - Incondicionalmente positivo: y_i(t) >= 0 para todo dt > 0
  %   - Conservación exacta de masa: sum(y) = sum(y0) a precisión de máquina
  t0 = t_span(1);
  tf = t_span(end);
  n_steps = ceil((tf - t0) / dt);
  dt = (tf - t0) / n_steps;

  t_out = linspace(t0, tf, n_steps + 1)';
  m = length(y0);
  Y_out = zeros(n_steps + 1, m);
  y = y0(:);
  Y_out(1, :) = y';
  I = eye(m);

  for k = 1:n_steps
    % --- Etapa 1 (Predictor Patankar-Euler) ---
    R0 = rate_matrix_fn(y);
    M1 = I - dt * R0;
    y1 = M1 \ y;

    % --- Etapa 2 (Corrector Patankar de orden 2) ---
    R1 = rate_matrix_fn(y1);

    % Flujos P_{ij} = R_{ij} * y_j (para i ~= j)
    P0 = R0; P0(1:m+1:end) = 0;
    P1 = R1; P1(1:m+1:end) = 0;

    F0 = P0 .* (y');   % flujo j -> i en y^n
    F1 = P1 .* (y1');  % flujo j -> i en y^(1)
    F_avg = 0.5 * (F0 + F1);

    % Matriz implícita M2 usando pesos y1 (siempre > 0 en cascada conectada)
    w = max(y1, realmin);
    M2 = I;
    for j = 1:m
      col_flux = F_avg(:, j) / w(j);
      M2(:, j) = M2(:, j) - dt * col_flux;
      M2(j, j) = M2(j, j) + dt * sum(col_flux);
    end

    y = M2 \ y;
    Y_out(k + 1, :) = y';
  end
end
