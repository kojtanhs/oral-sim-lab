function m = compute_pk_metrics(t, Cp, Y_p, Y_el)
  % Calcula métricas PK estándar a partir de perfiles temporales
  [m.Cmax, idx] = max(Cp);
  m.Tmax = t(idx);
  m.AUC  = trapz(t, Cp);          % Área bajo la curva [mg*min/L]
  m.Fa   = Y_p(end) + Y_el(end);  % Fracción total absorbida [%]
end
