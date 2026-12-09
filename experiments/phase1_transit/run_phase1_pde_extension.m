% ==============================================================================
% EXTENSIÓN FASE 1: EDP de Dispersión (FVM) con Vaciado Gástrico Variable
% Comparativa frente a CAT (N=7) y benchmark ode45 vs. ode23s vs. lsode (BDF)
% Ejecutar desde la raíz:
%   octave --no-gui experiments/phase1_transit/run_phase1_pde_extension.m
% ==============================================================================
clear; clc; close all;

fprintf('Iniciando simulación de Extensión Fase 1 (EDP-FVM)...\n');
fflush(stdout);

% 1. Datos y parámetros fisiológicos (Yu et al., 1996)
raw = csvread('data/yu1996_transit.csv', 1, 0);
t_exp = raw(:, 1)';
y_exp = raw(:, 2)';

T_si = 199;                 % [min]
L    = 350;                 % [cm]
v    = L / T_si;            % [cm/min]
alpha_min = 0.78 * 60;      % [cm^2/min]
N_cat = 7;

t_grid = linspace(0, 600, 601);

% Configurar lsode (BDF/Gear compilado en Fortran)
lsode_options('integration method', 'stiff');
lsode_options('relative tolerance', 1e-6);
lsode_options('absolute tolerance', 1e-8);

% 2. Escenarios de vaciado gástrico: pulso rápido, ayunas, posprandial
T_ge_list = [0.5, 15, 60];
M_ref = 100;

Y_pde_colon = zeros(length(T_ge_list), length(t_grid));
Y_cat_colon = zeros(length(T_ge_list), length(t_grid));

for i = 1:length(T_ge_list)
  Ks = 1 / T_ge_list(i);
  fprintf('  -> Resolviendo escenario T_ge = %.1f min (M = %d)...\n', T_ge_list(i), M_ref);
  fflush(stdout);

  % EDP-FVM con lsode (nota: lsode usa firma @(y, t), invertida respecto a ode45)
  [A, z_c, dz, Pe_c] = transit_dispersion_fvm_matrix(M_ref, L, v, alpha_min, Ks);
  A_full = full(A);
  y0_pde = zeros(M_ref + 2, 1);
  y0_pde(1) = 100;

  Y_pde = lsode({@(y, t) A * y, @(y, t) A_full}, y0_pde, t_grid);
  Y_pde_colon(i, :) = Y_pde(:, end)';

  if i == 2
    U_fasted = Y_pde(:, 2:M_ref+1);
    mass_tot = Y_pde(:, 1) + dz * sum(U_fasted, 2) + Y_pde(:, end);
    max_mass_err = max(abs(mass_tot - 100));
  end

  % CAT (N=7) con el mismo estómago
  y0_cat = zeros(N_cat + 2, 1);
  y0_cat(1) = 100;
  opts_c = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
  [~, Y_cat] = ode45(@(t, y) transit_compartmental_ge_ode(t, y, N_cat, T_si, Ks), ...
                     t_grid, y0_cat, opts_c);
  Y_cat_colon(i, :) = Y_cat(:, end)';
end

fprintf('==========================================================================\n');
fprintf('  VERIFICACIÓN FVM (M = %d, Pe_celda = %.3f, T_ge = 15 min)\n', M_ref, Pe_c);
fprintf('  Error máximo de conservación de masa: %.3e %%\n', max_mass_err);
fprintf('==========================================================================\n');

% 3. Benchmark numérico: Rigidez de la EDP (RelTol = 1e-4, AbsTol = 1e-6)
M_list = [20, 40, 80, 120];
Ks_bench = 1 / 15;
opts_rk = odeset('RelTol', 1e-4, 'AbsTol', 1e-6);
lsode_options('relative tolerance', 1e-4);
lsode_options('absolute tolerance', 1e-6);

fprintf('  M   | Pe_dz | ode45: pasos (t CPU)   | ode23s: pasos (t CPU)  | lsode (t CPU)\n');
fprintf('--------------------------------------------------------------------------\n');
fflush(stdout);

fid = fopen('results/tables/phase1_pde_benchmark.tex', 'w');
fprintf(fid, '\\begin{tabular}{@{}ccccccc@{}}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '$M$ & $\\mathrm{Pe}_{\\Delta z}$ & Pasos \\texttt{ode45} & $t_{\\text{ode45}}$ (s) & Pasos \\texttt{ode23s} & $t_{\\text{ode23s}}$ (s) & $t_{\\text{lsode}}$ (s) \\\\\n');
fprintf(fid, '\\midrule\n');

for k = 1:length(M_list)
  M = M_list(k);
  [A, ~, ~, Pe_k] = transit_dispersion_fvm_matrix(M, L, v, alpha_min, Ks_bench);
  A_full = full(A);
  y0 = zeros(M + 2, 1);
  y0(1) = 100;
  opts_ros = odeset('RelTol', 1e-4, 'AbsTol', 1e-6, 'Jacobian', A);

  tic;
  [t45, ~] = ode45(@(t, y) A * y, [0, 600], y0, opts_rk);
  cpu45 = toc;

  tic;
  [t23, ~] = ode23s(@(t, y) A * y, [0, 600], y0, opts_ros);
  cpu23 = toc;

  tic;
  lsode({@(y, t) A * y, @(y, t) A_full}, y0, [0, 600]);
  cpu_ls = toc;

  fprintf(' %3d  | %.3f | %6d (%.4f s)      | %5d (%.4f s)       | %.4f s\n', ...
          M, Pe_k, length(t45), cpu45, length(t23), cpu23, cpu_ls);
  fflush(stdout);

  fprintf(fid, '%d & %.3f & %d & %.4f & %d & %.4f & %.4f \\\\\n', ...
          M, Pe_k, length(t45), cpu45, length(t23), cpu23, cpu_ls);
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
fclose(fid);
fprintf('==========================================================================\n');

% 4. Gráficas y exportación a PDF
hf = figure('Name', 'Extensión Fase 1: EDP con Vaciado Gástrico', ...
            'Position', [100, 100, 1050, 430]);

subplot(1, 2, 1);
plot(t_grid, Y_pde_colon(1, :), 'k-',  'LineWidth', 1.7); hold on;
plot(t_grid, Y_pde_colon(2, :), 'b-',  'LineWidth', 1.7);
plot(t_grid, Y_pde_colon(3, :), 'r-',  'LineWidth', 1.7);
plot(t_grid, Y_cat_colon(2, :), 'b--', 'LineWidth', 1.4);
plot(t_grid, Y_cat_colon(3, :), 'r--', 'LineWidth', 1.4);
plot(t_exp,  y_exp, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
grid on; box on;
xlabel('Tiempo (min)'); ylabel('Porcentaje de dosis en el colon (%)');
title('EDP-FVM (sólida) vs. CAT N=7 (guiones)');
legend('EDP (T_{ge}=0.5 min)', 'EDP (ayunas, 15 min)', 'EDP (fed, 60 min)', ...
       'CAT (ayunas, 15 min)', 'CAT (fed, 60 min)', 'Datos exp. (tránsito puro)', ...
       'Location', 'southeast');
xlim([0 600]); ylim([0 105]);

subplot(1, 2, 2);
t_snaps = [30, 90, 150, 210, 270];
colors = {'k', 'b', 'g', 'm', 'r'};
hold on;
for s = 1:length(t_snaps)
  idx_t = find(t_grid == t_snaps(s), 1);
  plot(z_c, U_fasted(idx_t, :), 'Color', colors{s}, 'LineWidth', 1.6);
end
grid on; box on;
xlabel('Posición axial z (cm)');
ylabel('Densidad lineal de dosis u(z,t) (%/cm)');
title('Propagación del pulso en el intestino (T_{ge} = 15 min)');
legend('t = 30 min', 't = 90 min', 't = 150 min', 't = 210 min', 't = 270 min', ...
       'Location', 'northeast');
xlim([0 L]);

set(hf, 'PaperUnits', 'inches', 'PaperPosition', [0 0 10.5 4.3], 'PaperSize', [10.5 4.3]);
print(hf, 'results/figures/phase1_pde_gastric.pdf', '-dpdf');
fprintf('Figura guardada en: results/figures/phase1_pde_gastric.pdf\n');
fprintf('Tabla guardada en:  results/tables/phase1_pde_benchmark.tex\n');
