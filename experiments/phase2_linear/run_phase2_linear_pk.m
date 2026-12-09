% ==============================================================================
% FASE 2: Modelo CAT Lineal vs. EDP-FVM con Absorción Pasiva y PK Sistémico
% Ejecutar desde la raíz:
%   octave --no-gui experiments/phase2_linear/run_phase2_linear_pk.m
% ==============================================================================
clear; clc; close all;

fprintf('Iniciando simulación de Fase 2 (CAT Lineal + PK vs. EDP-FVM)...\n');
fflush(stdout);

% 1. Parámetros fisiológicos y farmacocinéticos base
T_si = 199;                 % Tiempo medio tránsito SI [min]
L    = 350;                 % Longitud SI [cm]
v    = L / T_si;            % Velocidad axial [cm/min]
alpha_min = 0.78 * 60;      % Dispersión [cm^2/min]
N_cat = 7;
M_pde = 100;

T_ge = 15;                  % Vaciado gástrico en ayunas [min]
Ks   = 1 / T_ge;            % [1/min]
Dose = 100;                 % Dosis oral [mg]
Vd   = 50;                  % Volumen de distribución [L]
Ke   = log(2) / 180;        % Constante de eliminación (t1/2 = 3 h) [1/min]

lsode_options('integration method', 'stiff');
lsode_options('relative tolerance', 1e-6);
lsode_options('absolute tolerance', 1e-8);

% ------------------------------------------------------------------------------
% 2. Curva Fa vs. Número de Absorción (An)
% ------------------------------------------------------------------------------
An_grid = linspace(0, 6, 121);
Fa_tank = 100 * (2 * An_grid ./ (1 + 2 * An_grid));
Fa_cat  = 100 * (1 - (1 + (2/7) * An_grid).^(-7));
Fa_plug = 100 * (1 - exp(-2 * An_grid));

% Verificación numérica puntual de EDP-FVM sobre An seleccionados
An_pts = [0.2, 0.5, 1.0, 2.0, 4.0, 6.0];
Fa_pde_pts = zeros(size(An_pts));
t_long = [0, 1440]; % 24 h para asegurar tránsito completo

for j = 1:length(An_pts)
  Ka_j = 2 * An_pts(j) / T_si;
  [A_p, ~, ~] = pde_linear_pk_matrix(M_pde, L, v, alpha_min, Ks, Ka_j, Ke);
  y0_p = zeros(M_pde + 4, 1); y0_p(1) = 100;
  Yp = lsode({@(y, t) A_p * y, @(y, t) full(A_p)}, y0_p, t_long);
  Fa_pde_pts(j) = Yp(end, end - 1) + Yp(end, end);
end

% ------------------------------------------------------------------------------
% 3. Perfiles plasmáticos Cp(t) para 3 regímenes de permeabilidad
% ------------------------------------------------------------------------------
An_cases = [0.2, 1.0, 4.0];
labels   = {'Baja (An=0.2)', 'Media (An=1.0)', 'Alta (An=4.0)'};
t_pk     = linspace(0, 720, 721); % 12 horas

Cp_cat = zeros(length(An_cases), length(t_pk));
Cp_pde = zeros(length(An_cases), length(t_pk));

fprintf('=========================================================================\n');
fprintf('  Régimen        | Modelo  |  Fa (%%) | Cmax (mg/L) | Tmax (min) | AUC\n');
fprintf('-------------------------------------------------------------------------\n');

fid = fopen('results/tables/phase2_pk_metrics.tex', 'w');
fprintf(fid, '\\begin{tabular}{@{}llcccc@{}}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '\\textbf{Régimen ($An$)} & \\textbf{Modelo} & $F_a$ (\\%%) & $C_{\\max}$ (mg/L) & $T_{\\max}$ (min) & $\\mathrm{AUC}_{0-12\\text{h}}$ \\\\\n');
fprintf(fid, '\\midrule\n');

for i = 1:length(An_cases)
  Ka = 2 * An_cases(i) / T_si;

  % CAT (N=7)
  A_c = cat_linear_pk_matrix(N_cat, T_si, Ks, Ka, Ke);
  y0_c = zeros(N_cat + 4, 1); y0_c(1) = 100;
  Yc = lsode({@(y, t) A_c * y, @(y, t) full(A_c)}, y0_c, t_pk);
  Cp_cat(i, :) = (Dose / Vd) * (Yc(:, end - 1)' / 100);
  mc = compute_pk_metrics(t_pk, Cp_cat(i, :), Yc(:, end - 1), Yc(:, end));

  % EDP-FVM (M=100)
  [A_p, ~, dz] = pde_linear_pk_matrix(M_pde, L, v, alpha_min, Ks, Ka, Ke);
  y0_p = zeros(M_pde + 4, 1); y0_p(1) = 100;
  Yp = lsode({@(y, t) A_p * y, @(y, t) full(A_p)}, y0_p, t_pk);
  Cp_pde(i, :) = (Dose / Vd) * (Yp(:, end - 1)' / 100);
  mp = compute_pk_metrics(t_pk, Cp_pde(i, :), Yp(:, end - 1), Yp(:, end));

  % Verificar conservación de masa en el último caso
  if i == 2
    mass_c = sum(Yc, 2);
    mass_p = Yp(:, 1) + dz * sum(Yp(:, 2:M_pde+1), 2) + sum(Yp(:, M_pde+2:end), 2);
    err_mass_c = max(abs(mass_c - 100));
    err_mass_p = max(abs(mass_p - 100));
  end

  fprintf('  %-14s | CAT N=7 |  %5.2f  |    %.4f   |   %6.1f   | %6.1f\n', ...
          labels{i}, mc.Fa, mc.Cmax, mc.Tmax, mc.AUC);
  fprintf('  %-14s | EDP-FVM |  %5.2f  |    %.4f   |   %6.1f   | %6.1f\n', ...
          labels{i}, mp.Fa, mp.Cmax, mp.Tmax, mp.AUC);
  fflush(stdout);

  fprintf(fid, '%s & CAT ($N=7$) & %.2f & %.4f & %.1f & %.1f \\\\\n', ...
          labels{i}, mc.Fa, mc.Cmax, mc.Tmax, mc.AUC);
  fprintf(fid, '%s & EDP-FVM ($M=100$) & %.2f & %.4f & %.1f & %.1f \\\\\n', ...
          labels{i}, mp.Fa, mp.Cmax, mp.Tmax, mp.AUC);
  if i < length(An_cases)
    fprintf(fid, '\\addlinespace\n');
  end
end

fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
fclose(fid);

fprintf('-------------------------------------------------------------------------\n');
fprintf('  Error máx. balance de masa (An=1.0): CAT = %.2e %% | EDP = %.2e %%\n', ...
        err_mass_c, err_mass_p);
fprintf('=========================================================================\n');

% ------------------------------------------------------------------------------
% 4. Gráficas y exportación a PDF
% ------------------------------------------------------------------------------
hf = figure('Name', 'Fase 2: CAT Lineal vs. EDP-FVM', 'Position', [100, 100, 1050, 430]);

% Panel izquierdo: Fa vs. An
subplot(1, 2, 1);
plot(An_grid, Fa_cat,  'k-',  'LineWidth', 1.8); hold on;
plot(An_grid, Fa_plug, 'b--', 'LineWidth', 1.4);
plot(An_grid, Fa_tank, 'r:',  'LineWidth', 1.6);
plot(An_pts,  Fa_pde_pts, 'ko', 'MarkerFaceColor', 'g', 'MarkerSize', 6);
grid on; box on;
xlabel('Número de absorción An');
ylabel('Fracción de dosis absorbida F_a (%)');
title('Predicción de F_a vs. An');
legend('CAT (N = 7)', 'Flujo pistón (N \rightarrow \infty)', ...
       'Tanque único (N = 1)', 'EDP-FVM (M = 100)', 'Location', 'southeast');
xlim([0 6]); ylim([0 105]);

% Panel derecho: Perfiles plasmáticos Cp(t)
subplot(1, 2, 2);
cols = {'b', 'k', 'r'};
hold on;
for i = 1:length(An_cases)
  plot(t_pk / 60, Cp_cat(i, :), '-',  'Color', cols{i}, 'LineWidth', 1.7);
  plot(t_pk / 60, Cp_pde(i, :), '--', 'Color', cols{i}, 'LineWidth', 1.4);
end
grid on; box on;
xlabel('Tiempo (h)');
ylabel('Concentración plasmática C_p (mg/L)');
title('Perfiles plasmáticos: CAT (sólida) vs. EDP-FVM (guiones)');
legend('An=0.2 (CAT)', 'An=0.2 (EDP)', ...
       'An=1.0 (CAT)', 'An=1.0 (EDP)', ...
       'An=4.0 (CAT)', 'An=4.0 (EDP)', 'Location', 'northeast');
xlim([0 12]);

set(hf, 'PaperUnits', 'inches', 'PaperPosition', [0 0 10.5 4.3], 'PaperSize', [10.5 4.3]);
print(hf, 'results/figures/phase2_linear_pk.pdf', '-dpdf');
fprintf('Figura guardada en: results/figures/phase2_linear_pk.pdf\n');
fprintf('Tabla guardada en:  results/tables/phase2_pk_metrics.tex\n');
