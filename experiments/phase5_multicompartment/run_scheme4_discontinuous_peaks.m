% ==============================================================================
% ESQUEMA 4: Absorción Discontinua / Ventanas Múltiples (Doble Pico Real)
% Basado en el mecanismo de dos sitios absorbentes separados por compartimentos
% no absorbentes (Agoram et al., 2001).
% Ejecutar desde la raíz:
%   octave --no-gui experiments/phase5_multicompartment/run_scheme4_discontinuous_peaks.m
% ==============================================================================
clear; clc; close all;

fprintf('Iniciando Esquema 4: Absorción discontinua y doble pico geométrico...\n');
fflush(stdout);

N      = 7;
Ks     = 6.0;                 % Vaciado gástrico rápido [1/h]
Kt     = 1.50;                % Tránsito SI [1/h]
ke     = 1.20;                % Eliminación rápida para resolver el valle [1/h]
Vd_L   = 15.0;                % Volumen central [L]
Dose   = 300;                 % Dosis oral [mg]
t_grid = linspace(0, 12, 601);

% Escenario 1: Tasa uniforme moderada
Ka_unif = 0.45 * ones(N, 1);

% Escenario 2: Dos sitios de absorción (comp. 1 y comp. 6-7) separados por
% 4 compartimentos no absorbentes (comp. 2..5)
Ka_dual = [0.70; 0.0; 0.0; 0.0; 0.0; 2.80; 2.80];

cases(1).label  = 'Absorción uniforme';
cases(1).Ka_vec = Ka_unif;

cases(2).label  = 'Dos ventanas (doble pico)';
cases(2).Ka_vec = Ka_dual;

% Estado y (1 + 7 + 1 + 1 = 10 estados):
%   1    : Ys [%]
%   2..8 : Y_si(1..7) [%]
%   9    : Colon [%]
%   10   : A_sys [mg]
function dy = scheme4_ode(t, y, Ks, Kt, Ka_vec, ke, Dose)
  Ys    = y(1);
  Y_si  = y(2:8);
  A_sys = y(10);

  [dYs, dY_si, dCol, abs_pct] = gi_regional_windows(Ys, Y_si, Ks, Kt, Ka_vec);
  dA_sys = (Dose / 100) * abs_pct - ke * A_sys;
  dy = [dYs; dY_si; dCol; dA_sys];
end

Cp_mat  = zeros(2, length(t_grid));
Fa_vec  = zeros(2, 1);
peaks_t = cell(2, 1);
peaks_c = cell(2, 1);

fprintf('=================================================================================\n');
fprintf('  Escenario                 | Fa (%%) | Picos | Cmax,1 (Tmax,1) | Cmax,2 (Tmax,2)\n');
fprintf('---------------------------------------------------------------------------------\n');

fid = fopen('results/tables/scheme4_discontinuous.tex', 'w');
fprintf(fid, '\\begin{tabular}{@{}lcccc@{}}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '\\textbf{Patrón de Absorción} & $F_a$ (\\%%) & Picos & $C_{\\max,1}$ ($T_{\\max,1}$) & $C_{\\max,2}$ ($T_{\\max,2}$) \\\\\n');
fprintf(fid, '\\midrule\n');

y0 = zeros(10, 1); y0(1) = 100;
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

for c = 1:2
  [~, Y] = ode45(@(t, y) scheme4_ode(t, y, Ks, Kt, cases(c).Ka_vec, ke, Dose), ...
                 t_grid, y0, opts);

  elim_mg = ke * trapz(t_grid, Y(:, 10));
  abs_tot_mg = Y(end, 10) + elim_mg;
  Fa_vec(c) = 100 * abs_tot_mg / Dose;

  Cp = (Y(:, 10) / Vd_L)';
  Cp_mat(c, :) = Cp;

  % Detección geométrica de máximos locales (cambio de signo de dCp/dt)
  idx_peaks = find(diff(sign(diff(Cp))) < 0) + 1;
  peaks_t{c} = t_grid(idx_peaks);
  peaks_c{c} = Cp(idx_peaks);

  n_p = length(idx_peaks);
  p1_str = sprintf('%.2f (%.2f h)', peaks_c{c}(1), peaks_t{c}(1));
  if n_p >= 2
    p2_str = sprintf('%.2f (%.2f h)', peaks_c{c}(2), peaks_t{c}(2));
  else
    p2_str = '---';
  end

  fprintf('  %-25s |  %5.1f |   %d   | %-15s | %-15s\n', ...
          cases(c).label, Fa_vec(c), n_p, p1_str, p2_str);
  fprintf(fid, '%s & %.1f & %d & %s & %s \\\\\n', ...
          cases(c).label, Fa_vec(c), n_p, p1_str, p2_str);
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
fclose(fid);
fprintf('=================================================================================\n');

hf = figure('Name', 'Esquema 4: Absorción Discontinua y Perfil de Doble Pico', ...
            'Position', [100, 100, 680, 420]);
plot(t_grid, Cp_mat(1, :), 'k--', 'LineWidth', 1.6); hold on;
plot(t_grid, Cp_mat(2, :), 'b-',  'LineWidth', 1.9);
plot(peaks_t{2}, peaks_c{2}, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
grid on; box on;
xlabel('Tiempo (h)');
ylabel('Concentración plasmática C_p (mg/L)');
title('Esquema 4: Absorción uniforme vs. dos ventanas (doble pico)');
legend({cases(1).label, cases(2).label, 'Máximos locales'}, 'Location', 'northeast');
xlim([0 10]);

set(hf, 'PaperUnits', 'inches', 'PaperPosition', [0 0 6.8 4.2], 'PaperSize', [6.8 4.2]);
print(hf, 'results/figures/scheme4_discontinuous.pdf', '-dpdf');
fprintf('Figura guardada en: results/figures/scheme4_discontinuous.pdf\n');
fprintf('Tabla guardada en:  results/tables/scheme4_discontinuous.tex\n');
