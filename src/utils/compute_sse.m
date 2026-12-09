function val = compute_sse(y_pred, y_obs)
  val = sum((y_pred(:) - y_obs(:)).^2);
end
