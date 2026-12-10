% ==============================================================================
% ESQUEMA 3: Compartimento de Enterocito con Eflujo Saturable y Metabolismo Gut
% Compara:
%   1) Sin eflujo ni metabolismo (solo transferencia basolateral)
%   2) Con metabolismo intestinal de primer paso
%   3) Con metabolismo intestinal + eflujo activo saturable
% Ejecutar desde la raíz:
%   octave --no-gui experiments/phase5_multicompartment/run_scheme3_enterocyte_efflux_met.m
% ==============================================================================
clear; clc; close all;

fprintf('Iniciando Esquema 3: Enterocito con eflujo saturable y metabolismo...\n');
fflush(stdout);

N = 7;
p_base.Ks       = 4.0;               % Vaciado gástrico [1/h]
p_base.Kt       = 2.11;              % Tránsito SI [1/h]
p_base.k_abs    = 0.80;              % Captación lumen -> enterocito [1/h]
p_base.k_bas    = 1.20;              % Paso basolateral -> sistémico [1/h]
p_base.Ve       = 20 * ones(N, 1);   % Volumen enterocitos por segmento [mL]
p_base.Km_eff   = 0.05;              % Km de eflujo [mg/mL]
p_base.ke       = 0.35;              % Eliminación sistémica [1/h]
p_base.Vd_L     = 15.0;              % Volumen central [L]

Dose   = 200;                        % Dosis oral [mg]
t_grid = linspace(0, 12, 481);

% Tres escenarios comparativos
scenarios(1).label    = 'Sin eflujo ni metab.';
scenarios(1).k_met    = 0.0;
scenarios(1).Vmax_eff = zeros(N, 1);

scenarios(2).label    = 'Solo metabolismo gut';
scenarios(2).k_met    = 0.90;
scenarios(2).Vmax_eff = zeros(N, 1);

scenarios(3).label    = 'Metabolismo + eflujo';
scenarios(3).k_met    = 0.90;
scenarios(3).Vmax_eff = 12.0 * linspace(0.6, 1.4, N)'; % Mayor densidad distal

% Estado y (1 + 7 + 7 + 1 + 1 + 1 = 18 estados en mg):
%   1      : D_stom [mg]
%   2..8   : D_si(1..7) [mg]
%   9..15  : E_si(1..7) [mg]
%   16     : Colon_D [mg]
%   17     : Met_gut_cum [mg]
%   18     : A_sys [mg]
function dy = scheme3_ode(t, y, p, N)
  D_stom = y(1);
  D_si   = y(2:(1 + N));
  E_si   = y((2 + N):(1 + 2 * N));
  A_sys  = y(18);

  dD_stom = -p.Ks * D_stom;
  in_D1   =  p.Ks * D_stom;

  [dD_si, dE_si, dCol_D, abs_sys_mg, met_gut_mg] = gi_enterocyte_efflux_met( ...
      D_si, E_si, in_D1, p);

  dA_sys = abs_sys_mg - p.ke * A_sys;
  dy = [dD_stom; dD_si; dE_si; dCol_D; met_gut_mg; dA_sys];
end

Cp_mat  = zeros(3, length(t_grid));
Fg_mat  = zeros(3, 1);
Met_mat = zeros(3, 1);
Cmax_v  = zeros(3, 1);

fprintf('=============================================================================\n');
fprintf('  Escenario             | F_abs_sys (%%) | Metab Gut (%%) | Cmax (mg/L)\n');
fprintf('-----------------------------------------------------------------------------\n');

fid = fopen('results/tables/scheme3_enterocyte_efflux_met.tex', 'w');
fprintf(fid, '\\begin{tabular}{@{}lccc@{}}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '\\textbf{Escenario Pared Intestinal} & Entrada Sistémica (\\%%) & Metab. Gut (\\%%) & $C_{\\max}$ (mg/L) \\\\\n');
fprintf(fid, '\\midrule\n');

y0 = zeros(18, 1);
y0(1) = Dose;
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

for s = 1:3
  p = p_base;
  p.k_met    = scenarios(s).k_met;
  p.Vmax_eff = scenarios(s).Vmax_eff;

  [~, Y] = ode45(@(t, y) scheme3_ode(t, y, p, N), t_grid, y0, opts);

  elim_mg = p.ke * trapz(t_grid, Y(:, 18));
  abs_sys_total_mg = Y(end, 18) + elim_mg;

  Fg_mat(s)  = 100 * abs_sys_total_mg / Dose;
  Met_mat(s) = 100 * Y(end, 17) / Dose;
  Cp_mat(s, :) = (Y(:, 18) / p.Vd_L)';
  Cmax_v(s)  = max(Cp_mat(s, :));

  fprintf('  %-21s |      %5.1f     |     %5.1f     |    %6.2f\n', ...
          scenarios(s).label, Fg_mat(s), Met_mat(s), Cmax_v(s));
  fprintf(fid, '%s & %.1f & %.1f & %.2f \\\\\n', ...
          scenarios(s).label, Fg_mat(s), Met_mat(s), Cmax_v(s));
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
fclose(fid);
fprintf('=============================================================================\n');

hf = figure('Name', 'Esquema 3: Enterocito, Metabolismo Gut y Eflujo', ...
            'Position', [100, 100, 680, 420]);
plot(t_grid, Cp_mat(1, :), 'k-',  'LineWidth', 1.8); hold on;
plot(t_grid, Cp_mat(2, :), 'b--', 'LineWidth', 1.7);
plot(t_grid, Cp_mat(3, :), 'r:',  'LineWidth', 1.9);
grid on; box on;
xlabel('Tiempo (h)');
ylabel('Concentración central C_1 (mg/L)');
title('Esquema 3: Efecto del enterocito, metabolismo y eflujo');
legend({scenarios(1).label, scenarios(2).label, scenarios(3).label}, 'Location', 'northeast');
xlim([0 12]);

set(hf, 'PaperUnits', 'inches', 'PaperPosition', [0 0 6.8 4.2], 'PaperSize', [6.8 4.2]);
print(hf, 'results/figures/scheme3_enterocyte_efflux_met.pdf', '-dpdf');
fprintf('Figura guardada en: results/figures/scheme3_enterocyte_efflux_met.pdf\n');
fprintf('Tabla guardada en:  results/tables/scheme3_enterocyte_efflux_met.tex\n');
