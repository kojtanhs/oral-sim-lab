% ==============================================================================
% FASE 1: Comparación Modelo Compartimental vs. Dispersión (Yu et al., 1996)
% Ejecutar desde la raíz del proyecto:
%   octave --persist experiments/phase1_transit/run_phase1_comparison.m
% ==============================================================================
clear; clc; close all;

% 1. Cargar datos experimentales
raw = csvread('data/yu1996_transit.csv', 1, 0);
t_exp = raw(:, 1)';
y_exp = raw(:, 2)';

% 2. Parámetros fisiológicos
T_si = 199;                 % Tiempo medio de tránsito [min]
L    = 350;                 % Longitud del intestino delgado [cm]
v    = L / T_si;            % Velocidad axial [cm/min]
alpha_lit       = 0.49 * 60; % [cm^2/min]
alpha_fit_paper = 0.78 * 60; % [cm^2/min]

t_grid = linspace(0, 600, 601);

% 3. Verificación numérica: EDO (ode45) vs. Analítica para N = 7
N_ref = 7;
y0 = zeros(N_ref + 1, 1);
y0(1) = 100;
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

[~, Y_ode] = ode45(@(t, y) transit_compartmental_ode(t, y, N_ref, T_si), ...
                   t_grid, y0, opts);

Y7_ana = transit_compartmental_ana(t_grid, 7, T_si);
err_max_ode = max(abs(Y_ode(:, end)' - Y7_ana));

% 4. Evaluación de SSE y ajuste propio de alpha
sse_N1 = compute_sse(transit_compartmental_ana(t_exp, 1, T_si), y_exp);
sse_N5 = compute_sse(transit_compartmental_ana(t_exp, 5, T_si), y_exp);
sse_N7 = compute_sse(transit_compartmental_ana(t_exp, 7, T_si), y_exp);
sse_N9 = compute_sse(transit_compartmental_ana(t_exp, 9, T_si), y_exp);

sse_disp_lit   = compute_sse(transit_dispersion_ana(t_exp, L, v, alpha_lit), y_exp);
sse_disp_paper = compute_sse(transit_dispersion_ana(t_exp, L, v, alpha_fit_paper), y_exp);

obj_alpha = @(a_s) compute_sse(transit_dispersion_ana(t_exp, L, v, a_s * 60), y_exp);
[alpha_opt_s, sse_disp_opt] = fminbnd(obj_alpha, 0.05, 5.0);


% 5. Salida en terminal
fprintf('==============================================================\n');
fprintf('  VERIFICACIÓN EDO (N=7, ode45 vs Analítica): %.3e %%\n', err_max_ode);
fprintf('==============================================================\n');
fprintf('  Compartimental N = 1 | SSE = %8.2f (Ref: 3543)\n', sse_N1);
fprintf('  Compartimental N = 5 | SSE = %8.2f (Ref:   79)\n', sse_N5);
fprintf('  Compartimental N = 7 | SSE = %8.2f (Ref:    8)\n', sse_N7);
fprintf('  Compartimental N = 9 | SSE = %8.2f (Ref:   52)\n', sse_N9);
fprintf('  Dispersión (0.49)    | SSE = %8.2f (Ref:  130)\n', sse_disp_lit);
fprintf('  Dispersión (0.78)    | SSE = %8.2f (Ref:   20)\n', sse_disp_paper);
fprintf('  Dispersión (%.2f)    | SSE = %8.2f (Ajuste propio)\n', alpha_opt_s, sse_disp_opt);
fprintf('==============================================================\n');

% 6. Exportar tabla en LaTeX para \input{}
fid = fopen('results/tables/phase1_sse.tex', 'w');
fprintf(fid, '\\begin{tabular}{@{}lcc@{}}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '\\textbf{Modelo} & \\textbf{SSE (Octave)} & \\textbf{SSE (Yu et al., 1996)} \\\\\n');
fprintf(fid, '\\midrule\n');
fprintf(fid, 'Compartimental ($N=1$) & %.2f & 3543 \\\\\n', sse_N1);
fprintf(fid, 'Compartimental ($N=5$) & %.2f & 79 \\\\\n', sse_N5);
fprintf(fid, 'Compartimental ($N=7$, CAT) & %.2f & 8 \\\\\n', sse_N7);
fprintf(fid, 'Compartimental ($N=9$) & %.2f & 52 \\\\\n', sse_N9);
fprintf(fid, 'Dispersión ($\\alpha = 0.49\\,\\text{cm}^2/\\text{s}$) & %.2f & 130 \\\\\n', sse_disp_lit);
fprintf(fid, 'Dispersión ($\\alpha = 0.78\\,\\text{cm}^2/\\text{s}$) & %.2f & 20 \\\\\n', sse_disp_paper);
fprintf(fid, 'Dispersión (ajuste propio, $\\alpha = %.2f$) & %.2f & -- \\\\\n', alpha_opt_s, sse_disp_opt);
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
fclose(fid);

% 7. Generar y exportar figura en PDF
hf = figure('Name', 'Fase 1: Tránsito Intestinal', 'Position', [100, 100, 1000, 420]);

subplot(1, 2, 1);
plot(t_grid, transit_compartmental_ana(t_grid, 5, T_si), 'b--', 'LineWidth', 1.4); hold on;
plot(t_grid, Y7_ana, 'k-', 'LineWidth', 1.8);
plot(t_grid, transit_compartmental_ana(t_grid, 9, T_si), 'r:', 'LineWidth', 1.6);
plot(t_exp, y_exp, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4.5);
grid on; box on;
xlabel('Tiempo (min)'); ylabel('Porcentaje de dosis en el colon (%)');
title('Modelo Compartimental (N = 5, 7, 9)');
legend('N = 5', 'N = 7 (CAT)', 'N = 9', 'Datos exp.', 'Location', 'southeast');
xlim([0 600]); ylim([0 105]);

subplot(1, 2, 2);
plot(t_grid, Y7_ana, 'k-', 'LineWidth', 1.8); hold on;
plot(t_grid, transit_dispersion_ana(t_grid, L, v, alpha_lit), 'b:', 'LineWidth', 1.6);
plot(t_grid, transit_dispersion_ana(t_grid, L, v, alpha_fit_paper), 'r-.', 'LineWidth', 1.5);
plot(t_grid, transit_compartmental_ana(t_grid, 1, T_si), 'm--', 'LineWidth', 1.4);
plot(t_exp, y_exp, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4.5);
grid on; box on;
xlabel('Tiempo (min)'); ylabel('Porcentaje de dosis en el colon (%)');
title('CAT (N = 7) vs. Dispersión vs. Tanque único');
legend('CAT (N = 7)', 'Disp. (\alpha = 0.49)', 'Disp. (\alpha = 0.78)', ...
       'Tanque único (N = 1)', 'Datos exp.', 'Location', 'southeast');
xlim([0 600]); ylim([0 105]);

set(hf, 'PaperUnits', 'inches', 'PaperPosition', [0 0 10 4.2], 'PaperSize', [10 4.2]);
print(hf, 'results/figures/phase1_transit.pdf', '-dpdf');
fprintf('Figura guardada en: results/figures/phase1_transit.pdf\n');
fprintf('Tabla guardada en:  results/tables/phase1_sse.tex\n');
