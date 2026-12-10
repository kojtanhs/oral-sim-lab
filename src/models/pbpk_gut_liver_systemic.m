function [dC_liv, dA_cent, dA_per, met_liv_mg, ren_el_mg] = pbpk_gut_liver_systemic( ...
    C_liv, A_cent, A_per, abs_gut_mg_h, p)
  % Modelo semi-PBPK entero-hepático con extracción hepática saturable de primer paso
  % C_liv        : concentración en hígado [mg/L]
  % A_cent       : cantidad en plasma/compartimento central [mg]
  % A_per        : cantidad en compartimento tisular periférico [mg]
  % abs_gut_mg_h : tasa de absorción neta desde pared intestinal hacia vena porta [mg/h]
  % p.QH         : flujo sanguíneo hepático [L/h] (ej. 90 L/h ayunas, 120 L/h posprandial)
  % p.V_liv      : volumen hepático [L] (ej. 1.8 L)
  % p.V_cent     : volumen central [L]
  % p.fu         : fracción libre en plasma [-]
  % p.Vmax_H     : capacidad metabólica hepática máxima [mg/h]
  % p.Km_H       : constante de Michaelis-Menten hepática [mg/L]
  % p.CL_R       : depuración renal [L/h]
  % p.k12, p.k21 : intercambio con compartimento tisular periférico [1/h]

  Cp = A_cent / p.V_cent; % [mg/L]
  Cu_liv = p.fu * C_liv;

  % Metabolismo hepático saturable [mg/h]
  met_liv_mg = (p.Vmax_H * Cu_liv) / (p.Km_H + Cu_liv);

  % Balance dinámico en hígado (vena porta + arteria hepática - salida venosa - metabolismo)
  dC_liv = (abs_gut_mg_h + p.QH * Cp - p.QH * C_liv - met_liv_mg) / p.V_liv;

  % Eliminación renal desde plasma [mg/h]
  ren_el_mg = p.CL_R * Cp;

  % Balance en compartimento central (entrada desde vena hepática - retorno arterial - renal - tejidos)
  dA_cent = p.QH * C_liv - p.QH * Cp - ren_el_mg - p.k12 * A_cent + p.k21 * A_per;

  % Compartimento tisular periférico
  dA_per  = p.k12 * A_cent - p.k21 * A_per;
end
