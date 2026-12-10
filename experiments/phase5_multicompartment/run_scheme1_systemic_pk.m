% ==============================================================================
% ESQUEMA 1: Acoplamiento GI (CAT N=7) con PK Sistémico de 1, 2 y 3 Compartimentos
% Ejecutar desde la raíz:
%   octave --no-gui experiments/phase5_multicompartment/run_scheme1_systemic_pk.m
% ==============================================================================
clear; clc; close all;

fprintf('Iniciando Esquema 1: PK sistémico de 1, 2 y 3 compartimentos...\n');
fflush(stdout);

% 1. Tránsito intestinal y absorción (unidades: horas, mg, L)
N_gi  = 7;
Ks    = 4.0;                % Vaciado gástrico [1/h]
T_si  = 3.32;               % Tiempo medio tránsito SI [h]
Kt    = N_gi / T_si;        % [1/h]
Ka    = 0.45;               % Tasa de absorción intestinal [1/h]
Dose  = 500;                % Dosis oral [mg]

% Parámetros sistémicos base (mismo V1 y k10 para comparar distribución)
pk_base.V1  = 15.0;         % Volumen central [L]
pk_base.k10 = 0.35;         % Eliminación desde compartimento 1 [1/h]
pk_base.k12 = 0.80;         % Central -> Periférico 1 [1/h]
pk_base.k21 = 0.40;         % Periférico 1 -> Central [1/h]
pk_base.k13 = 0.25;         % Central -> Periférico 2 [1/h]
pk_base.k31 = 0.08;         % Periférico 2 -> Central [1/h]

t_grid = linspace(0, 12, 481);
models_n = [1, 2, 3];
labels   = {'1 compartimento', '2 compartimentos', '3 compartimentos'};
Cp_mat   = zeros(length(models_n), length(t_grid));

% Estado GI: [Y_s, Y_1..Y_7, Y_colon, Y_elim_sist] en % de dosis (10 estados)
function dy = gi_plus_pk_ode(t, y, N_gi, Ks, Kt, Ka, Dose, pk)
  Ys   = y(1);
  Y_si = y(2:(N_gi + 1));
  Y_col = y(N_gi + 2);
  A_sys = y((N_gi + 3):end); % [mg] en compartimentos sistémicos 1..n

  % Flujo de absorción fraccional [%/h] -> convertido a [mg/h]
  abs_pct_rate = Ka * sum(Y_si);
  abs_mg_rate  = (Dose / 100) * abs_pct_rate;

  dYs = -Ks * Ys;
  dY_si = zeros(N_gi, 1);
  dY_si(1) = Ks * Ys - (Kt + Ka) * Y_si(1);
  for k = 2:N_gi
    dY_si(k) = Kt * Y_si(k - 1) - (Kt + Ka) * Y_si(k);
  end
  dY_col = Kt * Y_si(N_gi);

  dA_sys = pk_systemic_multicomp(A_sys, abs_mg_rate, pk);
  dy = [dYs; dY_si; dY_col; dA_sys];
end

fprintf('=========================================================================\n');
fprintf('  Modelo PK        | Cmax (mg/L) | Tmax (h) | AUC_0-12h (mg*h/L)\n');
fprintf('-------------------------------------------------------------------------\n');

fid = fopen('results/tables/scheme1_systemic_pk.tex', 'w');
fprintf(fid, '\\begin{tabular}{@{}lccc@{}}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '\\textbf{Esquema Sistémico} & $C_{\\max}$ (mg/L) & $T_{\\max}$ (h) & $\\mathrm{AUC}_{0-12\\text{h}}$ (mg$\\cdot$h/L) \\\\\n');
fprintf(fid, '\\midrule\n');

opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
for idx_m = 1:length(models_n)
  pk = pk_base;
  pk.n_comp = models_n(idx_m);

  y0 = zeros(N_gi + 2 + pk.n_comp, 1);
  y0(1) = 100; % 100% de dosis en estómago

  [~, Y_sol] = ode45(@(t, y) gi_plus_pk_ode(t, y, N_gi, Ks, Kt, Ka, Dose, pk), ...
                     t_grid, y0, opts);

  A1 = Y_sol(:, N_gi + 3);
  Cp = A1 / pk.V1;
  Cp_mat(idx_m, :) = Cp';

  [cmax, imax] = max(Cp);
  tmax = t_grid(imax);
  auc  = trapz(t_grid, Cp);

  fprintf('  %-16s |    %6.2f   |   %5.2f  |      %6.2f\n', ...
          labels{idx_m}, cmax, tmax, auc);
  fprintf(fid, '%s & %.2f & %.2f & %.2f \\\\\n', labels{idx_m}, cmax, tmax, auc);
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
fclose(fid);
fprintf('=========================================================================\n');

hf = figure('Name', 'Esquema 1: PK Sistémico 1, 2 y 3 Compartimentos', ...
            'Position', [100, 100, 680, 420]);
plot(t_grid, Cp_mat(1, :), 'k-',  'LineWidth', 1.8); hold on;
plot(t_grid, Cp_mat(2, :), 'b--', 'LineWidth', 1.7);
plot(t_grid, Cp_mat(3, :), 'r:',  'LineWidth', 1.9);
grid on; box on;
xlabel('Tiempo (h)');
ylabel('Concentración central C_1 (mg/L)');
title('Acoplamiento CAT (N=7) con PK de 1, 2 y 3 compartimentos');
legend(labels, 'Location', 'northeast');
xlim([0 12]);

set(hf, 'PaperUnits', 'inches', 'PaperPosition', [0 0 6.8 4.2], 'PaperSize', [6.8 4.2]);
print(hf, 'results/figures/scheme1_systemic_pk.pdf', '-dpdf');
fprintf('Figura guardada en: results/figures/scheme1_systemic_pk.pdf\n');
fprintf('Tabla guardada en:  results/tables/scheme1_systemic_pk.tex\n');
