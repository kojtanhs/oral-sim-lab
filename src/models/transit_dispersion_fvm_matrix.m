function [A, z_centers, dz, Pe_cell] = transit_dispersion_fvm_matrix(M, L, v, alpha_min, Ks)
  % Construye la matriz dispersa A del sistema lineal dy/dt = A*y
  % Estados: y = [Y_stomach; u_1; ...; u_M; Y_colon]  (tamaño M+2)
  % donde u_j es densidad lineal de masa [% dosis / cm].
  dz = L / M;
  z_centers = ((1:M)' - 0.5) * dz;
  Pe_cell = v * dz / alpha_min;

  % Coeficientes de flujo en caras interiores: J_{j+1/2} = cL*u_j - cR*u_{j+1}
  if Pe_cell <= 2
    cL = v / 2 + alpha_min / dz;
    cR = alpha_min / dz - v / 2;
  else
    % Respaldo upwind si la malla es muy gruesa (evita oscilaciones)
    cL = v + alpha_min / dz;
    cR = alpha_min / dz;
  end

  n = M + 2;
  A = spalloc(n, n, 3 * n);

  % Estómago (estado 1)
  A(1, 1) = -Ks;

  % Celda 1 (estado 2): frontera de entrada Danckwerts J_{1/2} = Ks * Y_s
  A(2, 1) =  Ks / dz;
  A(2, 2) = -cL / dz;
  A(2, 3) =  cR / dz;

  % Celdas interiores j = 2..M-1 (estados 3..M)
  for k = 3:M
    A(k, k - 1) =  cL / dz;
    A(k, k)     = -(cL + cR) / dz;
    A(k, k + 1) =  cR / dz;
  end

  % Celda M (estado M+1): frontera de salida du/dz = 0 -> J_{M+1/2} = v * u_M
  A(M + 1, M)     =  cL / dz;
  A(M + 1, M + 1) = -(cR + v) / dz;

  % Colon (estado M+2): acumula el flujo saliente J_{M+1/2}
  A(M + 2, M + 1) = v;
end
