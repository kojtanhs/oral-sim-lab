function A = cat_linear_pk_matrix(N, T_si, Ks, Ka, Ke)
  % Matriz dispersa A del sistema lineal dy/dt = A*y (% de dosis)
  % Estados:
  %   1       : Estómago (Y_s)
  %   2..N+1  : N compartimentos de intestino delgado (Y_1..Y_N)
  %   N+2     : Colon / no absorbido (Y_c)
  %   N+3     : Plasma (Y_p)
  %   N+4     : Eliminado (Y_el)
  Kt = N / T_si;
  n = N + 4;
  A = spalloc(n, n, 4 * n);

  % Estómago
  A(1, 1) = -Ks;

  % Compartimento 1 (duodeno/yeyuno proximal)
  A(2, 1) =  Ks;
  A(2, 2) = -(Kt + Ka);

  % Compartimentos 2..N
  for k = 3:(N + 1)
    A(k, k - 1) =  Kt;
    A(k, k)     = -(Kt + Ka);
  end

  % Colon
  A(N + 2, N + 1) = Kt;

  % Plasma (recibe absorción de los N compartimentos y elimina con Ke)
  A(N + 3, 2:(N + 1)) = Ka;
  A(N + 3, N + 3)     = -Ke;

  % Eliminado (para verificar balance de masa exacto = 100%)
  A(N + 4, N + 3) = Ke;
end
