% ==============================================================================
% FASE 3: Modelo CAT No Lineal (Cefatrizina) + Calibración Inversa + MPRK22
% Referencia: Yu & Amidon, Eur. J. Pharm. Biopharm. 45 (1998) 199-203
% Ejecutar desde la raíz:
%   octave --no-gui experiments/phase3_nonlinear/run_phase3_cefatrizine.m
% ==============================================================================
clear; clc; close all;

fprintf('Iniciando Fase 3: Calibración inversa (middle-out) de cefatrizina...\n');
fflush(stdout);

% 1. Parámetros fisiológicos fijos (Yu & Amidon, 1998) [h, mg, mL]
p_base.Ks   = 4.0;                  % Vaciado gástrico (T_ge = 0.25 h) [1/h]
p_base.Kt   = 2.11;                 % Tránsito SI (N=7) [1/h]
p_base.Vn   = 100 * ones(7, 1);     % Volumen medio por compartimento [mL]
p_base.Vd   = 14000;                % Volumen de distribución [mL]
p_base.ke   = 0.45;                 % Eliminación sistémica [1/h]

doses   = [250, 500, 1000];
ref_pas = [10, 12, 14];             % Tabla 2, Yu & Amidon (1998) [%]
ref_sat = [64, 49, 34];
ref_col = [16, 25, 33];
ref_deg = [10, 14, 19];
ref_Fa  = ref_pas + ref_sat;        % [74, 61, 48]

t_end = 12;
y0 = zeros(12, 1); y0(1) = 100;

% Función auxiliar para construir estructura p desde theta = log([Vmax_u, Km, Ka_pas, Kd_u])
function p = build_params(theta, p_base, dose)
  vals = exp(theta);
  p = p_base;
  p.Dose   = dose;
  p.Vmax   = vals(1) * [1; 1; 1; 0.5; 0; 0; 0]; % Transportador en comp. 1..4
  p.Km     = vals(2);
  p.Ka_pas = vals(3);
  p.Kd     = vals(4) * ones(7, 1);
end

% Objetivo de mínimos cuadrados sobre las 12 métricas de la Tabla 2 (usando MPRK22 rápido)
function err = calibration_obj(theta, p_base, doses, ref_pas, ref_sat, ref_col, ref_deg, y0, t_end)
  err = 0;
  for d = 1:length(doses)
    p = build_params(theta, p_base, doses(d));
    [t_m, Y] = mprk22_solver(@(y) cat_nonlinear_cefatrizine(y, p), [0, t_end], y0, 0.05);
    Fa_tot = Y(end, 11) + Y(end, 12);
    Fa_pas = p.Ka_pas * trapz(t_m, sum(Y(:, 2:8), 2));
    Fa_sat = Fa_tot - Fa_pas;
    F_col  = Y(end, 9);
    F_deg  = Y(end, 10);
    err = err + (Fa_pas - ref_pas(d))^2 + (Fa_sat - ref_sat(d))^2 ...
              + (F_col  - ref_col(d))^2 + (F_deg  - ref_deg(d))^2;
  end
end

% Resolver problema inverso con Nelder-Mead en espacio logarítmico (garantiza p > 0)
theta0 = log([80.0, 0.8, 0.15, 0.20]);
opt_fmin = optimset('MaxIter', 400, 'TolX', 1e-3, 'TolFun', 1e-3);
[theta_opt, sse_cal] = fminsearch(@(th) calibration_obj(th, p_base, doses, ...
                                  ref_pas, ref_sat, ref_col, ref_deg, y0, t_end), ...
                                  theta0, opt_fmin);
vals_opt = exp(theta_opt);

fprintf('  Calibración completada (SSE = %.2f):\n', sse_cal);
fprintf('  Vmax_u = %.2f mg/h | Km = %.3f mg/mL | Ka_pas = %.4f 1/h | Kd = %.4f 1/h\n', ...
        vals_opt(1), vals_opt(2), vals_opt(3), vals_opt(4));
fflush(stdout);

% ------------------------------------------------------------------------------
% 2. Simulación de alta precisión (ode45) y tabla comparativa vs. Tabla 2 (1998)
% ------------------------------------------------------------------------------
t_ode = linspace(0, t_end, 481);
Cp_all = zeros(length(doses), length(t_ode));

fprintf('=============================================================================\n');
fprintf('  Dosis | Fa (%%) [Ref] | Pas [Ref] | Sat [Ref] | Col [Ref] | Deg [Ref] | Cmax\n');
fprintf('-----------------------------------------------------------------------------\n');

fid = fopen('results/tables/phase3_cefatrizine_table.tex', 'w');
fprintf(fid, '\\begin{tabular}{@{}lcccccc@{}}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '\\textbf{Dosis} & $F_a$ (\\%%) [Ref.] & Pasiva [Ref.] & Saturable [Ref.] & Colon [Ref.] & Degrad. [Ref.] & $C_{\\max}$ (mg/L) \\\\\n');
fprintf(fid, '\\midrule\n');

for d = 1:length(doses)
  p = build_params(theta_opt, p_base, doses(d));
  rhs = @(t, y) cat_nonlinear_cefatrizine(y, p) * y;
  opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
  [t_sol, Y] = ode45(rhs, t_ode, y0, opts);

  Fa_tot = Y(end, 11) + Y(end, 12);
  Fa_pas = p.Ka_pas * trapz(t_sol, sum(Y(:, 2:8), 2));
  Fa_sat = Fa_tot - Fa_pas;
  F_col  = Y(end, 9);
  F_deg  = Y(end, 10);

  Cp = (p.Dose * (Y(:, 11) / 100)) / (p.Vd / 1000);
  Cp_all(d, :) = Cp';
  Cmax = max(Cp);

  fprintf(' %4d mg | %5.1f [%2d]  | %4.1f [%2d] | %4.1f [%2d] | %4.1f [%2d] | %4.1f [%2d] | %.2f\n', ...
          doses(d), Fa_tot, ref_Fa(d), Fa_pas, ref_pas(d), Fa_sat, ref_sat(d), ...
          F_col, ref_col(d), F_deg, ref_deg(d), Cmax);
  fprintf(fid, '%d mg & %.1f [%d] & %.1f [%d] & %.1f [%d] & %.1f [%d] & %.1f [%d] & %.2f \\\\\n', ...
          doses(d), Fa_tot, ref_Fa(d), Fa_pas, ref_pas(d), Fa_sat, ref_sat(d), ...
          F_col, ref_col(d), F_deg, ref_deg(d), Cmax);
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
fclose(fid);

% ------------------------------------------------------------------------------
% 3. Verificación numérica de MPRK22 (orden O(dt^2), masa y estrés vs. RK4)
% ------------------------------------------------------------------------------
p500 = build_params(theta_opt, p_base, 500);
rhs_500 = @(t, y) cat_nonlinear_cefatrizine(y, p500) * y;
rate_fn = @(y) cat_nonlinear_cefatrizine(y, p500);

opts_ref = odeset('RelTol', 1e-11, 'AbsTol', 1e-13);
[~, Y_ref] = ode45(rhs_500, [0, t_end], y0, opts_ref);
y_ref_end = Y_ref(end, :)';

dt_list = [0.1, 0.05, 0.025, 0.0125];
err_mprk = zeros(size(dt_list));
mass_err = zeros(size(dt_list));

fprintf('=============================================================================\n');
fprintf('  VERIFICACIÓN MPRK22 (500 mg): Convergencia O(dt^2) y Conservación de Masa\n');
fprintf('  dt (h) | Error L2 vs. Ref | Orden empírico | Error Masa | min(Y)\n');
fprintf('-----------------------------------------------------------------------------\n');

for k = 1:length(dt_list)
  [~, Ym] = mprk22_solver(rate_fn, [0, t_end], y0, dt_list(k));
  err_mprk(k) = norm(Ym(end, :)' - y_ref_end);
  mass_err(k) = max(abs(sum(Ym, 2) - 100));
  min_val = min(Ym(:));
  if k == 1
    ord_str = '  --  ';
  else
    ord = log2(err_mprk(k - 1) / err_mprk(k));
    ord_str = sprintf(' %.2f ', ord);
  end
  fprintf('  %.4f |    %.3e     |     %s     |  %.2e  | %.2e\n', ...
          dt_list(k), err_mprk(k), ord_str, mass_err(k), min_val);
end

% Prueba de estrés en paso grueso dt = 0.8 h: RK4 clásico vs. MPRK22
dt_coarse = 0.8;
n_c = round(t_end / dt_coarse);
Y_rk4 = zeros(n_c + 1, 12); Y_rk4(1, :) = y0';
y_tmp = y0;
for k = 1:n_c
  k1 = rhs_500(0, y_tmp);
  k2 = rhs_500(0, y_tmp + 0.5 * dt_coarse * k1);
  k3 = rhs_500(0, y_tmp + 0.5 * dt_coarse * k2);
  k4 = rhs_500(0, y_tmp + dt_coarse * k3);
  y_tmp = y_tmp + (dt_coarse / 6) * (k1 + 2*k2 + 2*k3 + k4);
  Y_rk4(k + 1, :) = y_tmp';
end
[~, Y_mp_c] = mprk22_solver(rate_fn, [0, t_end], y0, dt_coarse);

fprintf('-----------------------------------------------------------------------------\n');
fprintf('  PRUEBA DE ESTRÉS (dt = %.1f h): min(Y_RK4) = %+.3e | min(Y_MPRK22) = %+.3e\n', ...
        dt_coarse, min(Y_rk4(:)), min(Y_mp_c(:)));
fprintf('=============================================================================\n');

% ------------------------------------------------------------------------------
% 4. Gráficas y exportación a PDF
% ------------------------------------------------------------------------------
hf = figure('Name', 'Fase 3: Cefatrizina y MPRK22', 'Position', [100, 100, 1050, 430]);

subplot(1, 2, 1);
plot(t_ode, Cp_all(1, :), 'b-', 'LineWidth', 1.7); hold on;
plot(t_ode, Cp_all(2, :), 'k-', 'LineWidth', 1.7);
plot(t_ode, Cp_all(3, :), 'r-', 'LineWidth', 1.7);
grid on; box on;
xlabel('Tiempo (h)'); ylabel('Concentración plasmática C_p (mg/L)');
title('Cefatrizina: Perfiles plasmáticos no lineales (calibrados)');
legend('250 mg', '500 mg', '1000 mg', 'Location', 'northeast');
xlim([0 12]);

subplot(1, 2, 2);
loglog(dt_list, err_mprk, 'bo-', 'LineWidth', 1.7, 'MarkerFaceColor', 'b'); hold on;
ref_slope2 = err_mprk(1) * (dt_list / dt_list(1)).^2;
loglog(dt_list, ref_slope2, 'k--', 'LineWidth', 1.3);
grid on; box on;
xlabel('Tamaño de paso \Delta t (h)');
ylabel('Error global L_2 en t = 12 h (%)');
title('Convergencia de orden 2 del integrador MPRK22');
legend('MPRK22 (Octave)', 'Pendiente teórica O(\Delta t^2)', 'Location', 'southeast');

set(hf, 'PaperUnits', 'inches', 'PaperPosition', [0 0 10.5 4.3], 'PaperSize', [10.5 4.3]);
print(hf, 'results/figures/phase3_cefatrizine.pdf', '-dpdf');
fprintf('Figura guardada en: results/figures/phase3_cefatrizine.pdf\n');
fprintf('Tabla guardada en:  results/tables/phase3_cefatrizine_table.tex\n');
