% ==============================================================================
% FASE 4: Análisis de Sensibilidad Global (Sobol) y Población Virtual (MC)
% Modelo: CAT No Lineal (Cefatrizina 500 mg, parámetros calibrados en Fase 3)
% Integrador: MPRK22 (incondicionalmente positivo y conservativo)
% Ejecutar desde la raíz:
%   octave --no-gui experiments/phase4_extensions/run_phase4_global_sensitivity.m
% ==============================================================================
clear; clc; close all;

fprintf('Iniciando Fase 4: Sensibilidad Global (Sobol) + Población Virtual...\n');
fflush(stdout);

% 1. Parámetros nominales calibrados en Fase 3 (500 mg)
p_nom.Dose = 500;
p_nom.Vn   = 100 * ones(7, 1);
p_nom.Vd   = 14000;                  % [mL]
p_nom.ke   = 0.45;                   % [1/h]
p_nom.Kd   = 0.1052 * ones(7, 1);    % [1/h]

% 5 parámetros inciertos: [Ks, Kt, Vmax_u, Km, Ka_pas]
param_names = {'K_s (vaciado)', 'K_t (tránsito)', 'V_{max} (transp.)', ...
               'K_m (afinidad)', 'K_{a,pas} (pasiva)'};
param_tex   = {'$K_s$ (vaciado gástrico)', '$K_t$ (tránsito SI)', ...
               '$V_{\max}$ (capacidad saturable)', '$K_m$ (afinidad)', ...
               '$K_{a,\text{pas}}$ (absorción pasiva)'};

means = [4.0,  2.11, 50.54, 0.240, 0.0862];
cvs   = [0.50, 0.40, 0.50,  0.40,  0.50];
d     = length(means);

N_base = 300;                        % Total evaluaciones = N_base * (d + 2) = 2100
t_end  = 12;
dt     = 0.1;                        % 120 pasos por simulación (orden 2, masa exacta)
y0     = zeros(12, 1); y0(1) = 100;

% Función evaluadora de un individuo virtual x = [Ks, Kt, Vmax_u, Km, Ka_pas]
function [Fa, Cmax, Cp_vec, t_vec] = eval_virtual_subject(x, p_nom, y0, t_end, dt)
  p = p_nom;
  p.Ks     = x(1);
  p.Kt     = x(2);
  p.Vmax   = x(3) * [1; 1; 1; 0.5; 0; 0; 0];
  p.Km     = x(4);
  p.Ka_pas = x(5);

  [t_vec, Y] = mprk22_solver(@(y) cat_nonlinear_cefatrizine(y, p), [0, t_end], y0, dt);
  Fa     = Y(end, 11) + Y(end, 12);
  Cp_vec = (p.Dose * (Y(:, 11) / 100)) / (p.Vd / 1000);
  Cmax   = max(Cp_vec);
end

% 2. Generar matrices de Saltelli (semilla fija = 42)
[A, B] = sobol_lognormal_matrices(N_base, means, cvs, 42);

Fa_A   = zeros(N_base, 1); Cmax_A = zeros(N_base, 1);
Fa_B   = zeros(N_base, 1); Cmax_B = zeros(N_base, 1);
Fa_AB  = zeros(N_base, d); Cmax_AB = zeros(N_base, d);

% Evaluar primera simulación para conocer longitud de t_vec
[~, ~, ~, t_vec] = eval_virtual_subject(A(1, :), p_nom, y0, t_end, dt);
Cp_cohort = zeros(N_base, length(t_vec));

tic;
fprintf('  -> Evaluando matrices A y B (%d simulaciones)...\n', 2 * N_base);
fflush(stdout);
for k = 1:N_base
  [Fa_A(k), Cmax_A(k), cp_k, ~] = eval_virtual_subject(A(k, :), p_nom, y0, t_end, dt);
  Cp_cohort(k, :) = cp_k';
  [Fa_B(k), Cmax_B(k), ~, ~]    = eval_virtual_subject(B(k, :), p_nom, y0, t_end, dt);
end

for i = 1:d
  fprintf('  -> Evaluando matriz cruzada A_B^(%d) [%s]...\n', i, param_names{i});
  fflush(stdout);
  AB_i = A;
  AB_i(:, i) = B(:, i);
  for k = 1:N_base
    [Fa_AB(k, i), Cmax_AB(k, i), ~, ~] = eval_virtual_subject(AB_i(k, :), p_nom, y0, t_end, dt);
  end
end
t_total = toc;

% 3. Estimadores de Sobol (Saltelli 2010 para S_i, Jansen 1999 para S_Ti)
var_Fa   = var([Fa_A; Fa_B]);
var_Cmax = var([Cmax_A; Cmax_B]);

S1_Fa   = zeros(d, 1); ST_Fa   = zeros(d, 1);
S1_Cmax = zeros(d, 1); ST_Cmax = zeros(d, 1);

for i = 1:d
  S1_Fa(i)   = mean(Fa_B   .* (Fa_AB(:, i)   - Fa_A))   / var_Fa;
  ST_Fa(i)   = 0.5 * mean((Fa_A   - Fa_AB(:, i)).^2)    / var_Fa;

  S1_Cmax(i) = mean(Cmax_B .* (Cmax_AB(:, i) - Cmax_A)) / var_Cmax;
  ST_Cmax(i) = 0.5 * mean((Cmax_A - Cmax_AB(:, i)).^2)  / var_Cmax;
end

% Estadísticas poblacionales sobre la cohorte A + B (2*N_base = 600 individuos)
Fa_pop   = sort([Fa_A; Fa_B]);
Cmax_pop = sort([Cmax_A; Cmax_B]);
n_pop    = length(Fa_pop);
i05 = max(1, round(0.05 * n_pop));
i50 = round(0.50 * n_pop);
i95 = min(n_pop, round(0.95 * n_pop));

% 4. Impresión en terminal y exportación de tabla LaTeX
fprintf('=============================================================================\n');
fprintf('  COMPLETADO: %d simulaciones MPRK22 en %.2f s (%.2f ms/sim)\n', ...
        N_base * (d + 2), t_total, 1000 * t_total / (N_base * (d + 2)));
fprintf('  POBLACIÓN VIRTUAL (500 mg, n = %d):\n', n_pop);
fprintf('    Fa   : media = %.1f %% (DE = %.1f %%) | P5-P95 = [%.1f, %.1f] %%\n', ...
        mean(Fa_pop), std(Fa_pop), Fa_pop(i05), Fa_pop(i95));
fprintf('    Cmax : media = %.2f mg/L (DE = %.2f)  | P5-P95 = [%.2f, %.2f] mg/L\n', ...
        mean(Cmax_pop), std(Cmax_pop), Cmax_pop(i05), Cmax_pop(i95));
fprintf('=============================================================================\n');
fprintf('  Parámetro          | S_i(Fa) | S_Ti(Fa) | S_i(Cmax) | S_Ti(Cmax)\n');
fprintf('-----------------------------------------------------------------------------\n');

fid = fopen('results/tables/phase4_sobol_indices.tex', 'w');
fprintf(fid, '\\begin{tabular}{@{}lccccc@{}}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '\\textbf{Parámetro (CV)} & $S_i(F_a)$ & $S_{Ti}(F_a)$ & Interac. ($F_a$) & $S_i(C_{\\max})$ & $S_{Ti}(C_{\\max})$ \\\\\n');
fprintf(fid, '\\midrule\n');

for i = 1:d
  fprintf('  %-18s |  %+.3f  |   %.3f  |   %+.3f   |    %.3f\n', ...
          param_names{i}, S1_Fa(i), ST_Fa(i), S1_Cmax(i), ST_Cmax(i));
  fprintf(fid, '%s (%d\\%%) & %.3f & %.3f & %.3f & %.3f & %.3f \\\\\n', ...
          param_tex{i}, round(100 * cvs(i)), S1_Fa(i), ST_Fa(i), ...
          max(0, ST_Fa(i) - S1_Fa(i)), S1_Cmax(i), ST_Cmax(i));
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
fclose(fid);
fprintf('=============================================================================\n');

% 5. Gráficas y exportación a PDF
hf = figure('Name', 'Fase 4: Sensibilidad Global y Población Virtual', ...
            'Position', [100, 100, 1080, 440]);

% Panel izquierdo: Índices de Sobol (S_i vs S_Ti) para Fa
subplot(1, 2, 1);
bar_data = [max(S1_Fa, 0), ST_Fa];
hb = bar(1:d, bar_data);
set(hb(1), 'FaceColor', [0.20, 0.45, 0.78]);
set(hb(2), 'FaceColor', [0.85, 0.33, 0.10]);
set(gca, 'XTick', 1:d, 'XTickLabel', {'K_s', 'K_t', 'V_{max}', 'K_m', 'K_{a,pas}'});
grid on; box on;
ylabel('Índice de Sobol sobre F_a');
title('Sensibilidad Global de F_a (Cefatrizina 500 mg)');
legend('Primer orden (S_i)', 'Efecto total (S_{Ti})', 'Location', 'northeast');
ylim([0, max(ST_Fa) * 1.25]);

% Panel derecho: Banda de predicción poblacional Cp(t) (P5-P95 y mediana)
subplot(1, 2, 2);
Cp_sorted = sort(Cp_cohort, 1);
p05_cp = Cp_sorted(max(1, round(0.05 * N_base)), :);
p50_cp = Cp_sorted(round(0.50 * N_base), :);
p95_cp = Cp_sorted(min(N_base, round(0.95 * N_base)), :);

% Curva nominal determinista para contraste
[~, ~, Cp_nom, ~] = eval_virtual_subject(means, p_nom, y0, t_end, dt);

fill([t_vec; flipud(t_vec)], [p95_cp'; flipud(p05_cp')], [0.82, 0.88, 0.98], ...
     'EdgeColor', 'none'); hold on;
plot(t_vec, p50_cp, 'b-',  'LineWidth', 1.9);
plot(t_vec, Cp_nom, 'k--', 'LineWidth', 1.4);
grid on; box on;
xlabel('Tiempo (h)');
ylabel('Concentración plasmática C_p (mg/L)');
title(sprintf('Población Virtual (n=%d, 500 mg)', N_base));
legend('Intervalo 5%--95%', 'Mediana poblacional', 'Perfil nominal', ...
       'Location', 'northeast');
xlim([0 12]);

set(hf, 'PaperUnits', 'inches', 'PaperPosition', [0 0 10.8 4.4], 'PaperSize', [10.8 4.4]);
print(hf, 'results/figures/phase4_global_sensitivity.pdf', '-dpdf');
fprintf('Figura guardada en: results/figures/phase4_global_sensitivity.pdf\n');
fprintf('Tabla guardada en:  results/tables/phase4_sobol_indices.tex\n');
