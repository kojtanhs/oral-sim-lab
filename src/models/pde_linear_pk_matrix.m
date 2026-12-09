function [A, z_centers, dz] = pde_linear_pk_matrix(M, L, v, alpha_min, Ks, Ka, Ke)
  % Matriz dispersa A para EDP-FVM con absorción lineal y PK 1-compartimento
  % Estados:
  %   1       : Estómago (Y_s) [%]
  %   2..M+1  : Densidad lineal u_1..u_M [%/cm]
  %   M+2     : Colon (Y_c) [%]
  %   M+3     : Plasma (Y_p) [%]
  %   M+4     : Eliminado (Y_el) [%]
  [A_tr, z_centers, dz, ~] = transit_dispersion_fvm_matrix(M, L, v, alpha_min, Ks);

  n = M + 4;
  A = spalloc(n, n, nnz(A_tr) + 2 * M + 3);
  A(1:(M + 2), 1:(M + 2)) = A_tr;

  % Término de absorción -Ka*u en las M celdas intestinales
  for k = 2:(M + 1)
    A(k, k) = A(k, k) - Ka;
  end

  % Plasma: dY_p/dt = Ka * dz * sum(u_j) - Ke * Y_p
  A(M + 3, 2:(M + 1)) = Ka * dz;
  A(M + 3, M + 3)     = -Ke;

  % Eliminado
  A(M + 4, M + 3) = Ke;
end
