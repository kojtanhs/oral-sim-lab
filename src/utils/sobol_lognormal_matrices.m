function [A, B] = sobol_lognormal_matrices(N, means, cvs, seed)
  % Genera matrices A y B (N x d) con distribución log-normal exacta (media y CV)
  randn('state', seed);
  d = length(means);
  sigma_ln = sqrt(log(1 + cvs(:)' .^ 2));
  mu_ln    = log(means(:)') - 0.5 * (sigma_ln .^ 2);

  ZA = randn(N, d);
  ZB = randn(N, d);

  A = exp(repmat(mu_ln, N, 1) + repmat(sigma_ln, N, 1) .* ZA);
  B = exp(repmat(mu_ln, N, 1) + repmat(sigma_ln, N, 1) .* ZB);
end
