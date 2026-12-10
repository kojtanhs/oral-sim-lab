% ==============================================================================
% ESQUEMA 2: Estados No Disuelto (U) y Disuelto (D) por Compartimento
% Contrasta disolución rápida (alta solubilidad) vs. disolución limitada
% Acoplado a PK sistémico de 1 compartimento
% Ejecutar desde la raíz:
%   octave --no-gui experiments/phase5_multicompartment/run_scheme2_dissolution.m
% ==============================================================================
clear; clc; close all;

fprintf('Iniciando Esquema 2: Estados no disuelto y disuelto por compartimento...\n');
fflush(stdout);

N = 7;
p_base.Ks        = 4.0;             % [1/h]
p_base.Kt        = 2.11;            % [1/h]
p_base.Ka        = 0.50;            % [1/h]
p_base.Vs        = 250;             % Volumen gástrico [mL]
p_base.Vn        = 100 * ones(N, 1);% Volumen por compartimento SI [mL]
p_base.k_diss_s  = 1.5;             % [1/h]
p_base.k_diss_si = 2.0;             % [1/h]
p_base.ke        = 0.35;            % Eliminación sistémica [1/h]
p_base.Vd_L      = 15.0;            % Volumen de distribución [L]

Dose = 500;                         % Dosis sólida oral [mg]
t_grid = linspace(0, 12, 481);

% Dos regímenes: alta solubilidad vs. solubilidad limitada
cases(1).label = 'Alta solubilidad (Cs = 2.0 mg/mL)';
cases(1).Cs_s  = 2.0;
cases(1).Cs_si = 2.0;

cases(2).label = 'Solubilidad limitada (Cs = 0.08 mg/mL)';
cases(2).Cs_s  = 0.08;
cases(2).Cs_si = 0.08;

% Estado y (1 + 1 + 7 + 7 + 1 + 1 + 1 = 19 estados en mg):
%   1      : U_stom
%   2      : D_stom
%   3..9   : U_si(1..7)
%   10..16 : D_si(1..7)
%   17     : Colon_U
%   18     : Colon_D
%   19     : A_sys [mg] (con eliminación k_e * A_sys)
function dy = scheme2_ode(t, y, p, N)
  U_stom = y(1);
  D_stom = y(2);
  U_si   = y(3:(2 + N));
  D_si   = y((3 + N):(2 + 2 * N));
  A_sys  = y(end);

  dU_stom_out = 0;
  dD_stom_out = 0;
  [dU, dD, dCol_U, dCol_D, abs_mg] = gi_undissolved_dissolved( ...
      U_si, D_si, U_stom, D_stom, p);

  dA_sys = abs_mg - p.ke * A_sys;
  dy = [dU_stom_out; dD_stom_out; dU; dD; dCol_U; dCol_D; dA_sys];
end

Cp_res = zeros(2, length(t_grid));
Fa_res = zeros(2, 1);
Col_res = zeros(2, 1);

fprintf('=========================================================================\n');
fprintf('  Escenario                          | Fa (%%) | Colon (%%) | Cmax (mg/L)\n');
fprintf('-------------------------------------------------------------------------\n');

fid = fopen('results/tables/scheme2_dissolution.tex', 'w');
fprintf(fid, '\\begin{tabular}{@{}lccc@{}}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '\\textbf{Escenario de Disolución} & $F_a$ (\\%%) & Colon Total (\\%%) & $C_{\\max}$ (mg/L) \\\\\n');
fprintf(fid, '\\midrule\n');

y0 = zeros(2 + 2 * N + 3, 1);
y0(1) = Dose; % Toda la dosis inicia como sólido no disuelto en el estómago

opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
for c = 1:2
  p = p_base;
  p.Cs_s  = cases(c).Cs_s;
  p.Cs_si = cases(c).Cs_si;

  [~, Y] = ode45(@(t, y) scheme2_ode(t, y, p, N), t_grid, y0, opts);

  elim_mg = p.ke * trapz(t_grid, Y(:, end));
  abs_total_mg = Y(end, end) + elim_mg;
  Fa_res(c)  = 100 * abs_total_mg / Dose;
  Col_res(c) = 100 * (Y(end, 17) + Y(end, 18)) / Dose;
  Cp_res(c, :) = (Y(:, end) / p.Vd_L)';

  fprintf('  %-34s |  %5.1f |    %5.1f  |    %6.2f\n', ...
          cases(c).label, Fa_res(c), Col_res(c), max(Cp_res(c, :)));
  fprintf(fid, '%s & %.1f & %.1f & %.2f \\\\\n', ...
          cases(c).label, Fa_res(c), Col_res(c), max(Cp_res(c, :)));
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
fclose(fid);
fprintf('=========================================================================\n');

hf = figure('Name', 'Esquema 2: Efecto de la Solubilidad en Disolución y Absorción', ...
            'Position', [100, 100, 680, 420]);
plot(t_grid, Cp_res(1, :), 'b-',  'LineWidth', 1.8); hold on;
plot(t_grid, Cp_res(2, :), 'r--', 'LineWidth', 1.8);
grid on; box on;
xlabel('Tiempo (h)');
ylabel('Concentración plasmática C_p (mg/L)');
title('Esquema 2: Solubilidad limitada vs. alta solubilidad (500 mg)');
legend({cases(1).label, cases(2).label}, 'Location', 'northeast');
xlim([0 12]);

set(hf, 'PaperUnits', 'inches', 'PaperPosition', [0 0 6.8 4.2], 'PaperSize', [6.8 4.2]);
print(hf, 'results/figures/scheme2_dissolution.pdf', '-dpdf');
fprintf('Figura guardada en: results/figures/scheme2_dissolution.pdf\n');
fprintf('Tabla guardada en:  results/tables/scheme2_dissolution.tex\n');
