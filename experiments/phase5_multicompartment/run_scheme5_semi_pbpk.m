% ==============================================================================
% ESQUEMA 5: Modelo Semi-PBPK Entero-Hepático (Primer Paso Saturable + Flujo QH)
% Compara:
%   1) Dosis baja (50 mg) en ayunas (QH = 90 L/h) -> alta extracción primer paso
%   2) Dosis alta (200 mg) en ayunas (QH = 90 L/h) -> saturación parcial hepática
%   3) Dosis baja (50 mg) posprandial (QH = 120 L/h) -> efecto flujo hepático
% Ejecutar desde la raíz:
%   octave --no-gui experiments/phase5_multicompartment/run_scheme5_semi_pbpk.m
% ==============================================================================
clear; clc; close all;

fprintf('Iniciando Esquema 5: Semi-PBPK entero-hepático con primer paso...\n');
fflush(stdout);

N = 7;
p_base.Ks     = 4.0;          % Vaciado gástrico [1/h]
p_base.Kt     = 2.11;         % Tránsito SI [1/h]
p_base.Ka     = 0.90;         % Absorción intestinal hacia vena porta [1/h]
p_base.V_liv  = 1.8;          % Volumen hepático [L]
p_base.V_cent = 12.0;         % Volumen central [L]
p_base.fu     = 0.15;         % Fracción libre en plasma [-]
p_base.Vmax_H = 180.0;        % Capacidad metabólica hepática [mg/h]
p_base.Km_H   = 0.25;         % Km hepático [mg/L]
p_base.CL_R   = 2.5;          % Depuración renal [L/h]
p_base.k12    = 0.60;         % Intercambio central -> tejido periférico [1/h]
p_base.k21    = 0.30;         % Tejido periférico -> central [1/h]

cases(1).label = '50 mg ayunas (QH=90 L/h)';
cases(1).Dose  = 50;
cases(1).QH    = 90.0;

cases(2).label = '200 mg ayunas (QH=90 L/h)';
cases(2).Dose  = 200;
cases(2).QH    = 90.0;

cases(3).label = '50 mg posprandial (QH=120 L/h)';
cases(3).Dose  = 50;
cases(3).QH    = 120.0;

t_grid = linspace(0, 12, 601);

% Estado y (1 + 7 + 1 + 1 + 1 + 1 + 1 + 1 = 14 estados):
%   1      : Ys [%]
%   2..8   : Y_si(1..7) [%]
%   9      : Colon [%]
%   10     : C_liv [mg/L]
%   11     : A_cent [mg]
%   12     : A_per [mg]
%   13     : Met_liv_cum [mg]
%   14     : Ren_el_cum [mg]
function dy = scheme5_ode(t, y, p, N)
  Ys     = y(1);
  Y_si   = y(2:8);
  C_liv  = y(10);
  A_cent = y(11);
  A_per  = y(12);

  dYs = -p.Ks * Ys;
  dY_si = zeros(N, 1);
  dY_si(1) = p.Ks * Ys - (p.Kt + p.Ka) * Y_si(1);
  for n = 2:N
    dY_si(n) = p.Kt * Y_si(n - 1) - (p.Kt + p.Ka) * Y_si(n);
  end
  dCol = p.Kt * Y_si(N);

  abs_gut_mg_h = (p.Dose / 100) * p.Ka * sum(Y_si);
  [dC_liv, dA_cent, dA_per, met_liv_mg, ren_el_mg] = pbpk_gut_liver_systemic( ...
      C_liv, A_cent, A_per, abs_gut_mg_h, p);

  dy = [dYs; dY_si; dCol; dC_liv; dA_cent; dA_per; met_liv_mg; ren_el_mg];
end

Cp_mat  = zeros(3, length(t_grid));
Cmax_v  = zeros(3, 1);
AUC_v   = zeros(3, 1);
MetH_v  = zeros(3, 1);
F_oral  = zeros(3, 1);

fprintf('===================================================================================\n');
fprintf('  Escenario                      | Metab. Hep (%%) | F_sis (%%) | Cmax (mg/L) | AUC\n');
fprintf('-----------------------------------------------------------------------------------\n');

fid = fopen('results/tables/scheme5_semi_pbpk.tex', 'w');
fprintf(fid, '\\begin{tabular}{@{}lcccc@{}}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '\\textbf{Escenario Semi-PBPK} & Metab. Hep. (\\%%) & $F_{\\text{sist}}$ (\\%%) & $C_{\\max}$ (mg/L) & $\\mathrm{AUC}_{0-12\\text{h}}$ \\\\\n');
fprintf(fid, '\\midrule\n');

y0 = zeros(14, 1); y0(1) = 100;
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

for c = 1:3
  p = p_base;
  p.Dose = cases(c).Dose;
  p.QH   = cases(c).QH;

  [~, Y] = ode45(@(t, y) scheme5_ode(t, y, p, N), t_grid, y0, opts);

  Cp = (Y(:, 11) / p.V_cent)';
  Cp_mat(c, :) = Cp;
  Cmax_v(c) = max(Cp);
  AUC_v(c)  = trapz(t_grid, Cp);
  MetH_v(c) = 100 * Y(end, 13) / p.Dose;

  % Fracción de dosis que escapa al primer paso hepático (sistémica + renal)
  sys_tot_mg = Y(end, 11) + Y(end, 12) + Y(end, 14) + p.V_liv * Y(end, 10);
  F_oral(c)  = 100 * sys_tot_mg / p.Dose;

  fprintf('  %-30s |     %5.1f      |   %5.1f   |    %6.3f   | %6.2f\n', ...
          cases(c).label, MetH_v(c), F_oral(c), Cmax_v(c), AUC_v(c));
  fprintf(fid, '%s & %.1f & %.1f & %.3f & %.2f \\\\\n', ...
          cases(c).label, MetH_v(c), F_oral(c), Cmax_v(c), AUC_v(c));
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
fclose(fid);
fprintf('===================================================================================\n');

hf = figure('Name', 'Esquema 5: Semi-PBPK Entero-Hepático', ...
            'Position', [100, 100, 680, 420]);
plot(t_grid, Cp_mat(1, :), 'b-',  'LineWidth', 1.8); hold on;
plot(t_grid, Cp_mat(2, :), 'r-',  'LineWidth', 1.8);
plot(t_grid, Cp_mat(3, :), 'k--', 'LineWidth', 1.7);
grid on; box on;
xlabel('Tiempo (h)');
ylabel('Concentración plasmática C_p (mg/L)');
title('Esquema 5: Semi-PBPK con primer paso hepático saturable');
legend({cases(1).label, cases(2).label, cases(3).label}, 'Location', 'northeast');
xlim([0 12]);

set(hf, 'PaperUnits', 'inches', 'PaperPosition', [0 0 6.8 4.2], 'PaperSize', [6.8 4.2]);
print(hf, 'results/figures/scheme5_semi_pbpk.pdf', '-dpdf');
fprintf('Figura guardada en: results/figures/scheme5_semi_pbpk.pdf\n');
fprintf('Tabla guardada en:  results/tables/scheme5_semi_pbpk.tex\n');
