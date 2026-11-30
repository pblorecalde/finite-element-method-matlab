% FINITE ELEMENT METHOD - P2 quadratic elements, n = 2
% Academic project: Advanced Numerical Methods (UNED)
% Preserves original variables, numerical methods and console output.

clear; clc; close all;


%% --- Parametros de malla ---
n = 2;                 % numero de elementos
h = 1/n;               % longitud de elemento (uniforme)

% Nodos globales P2 (para n=2): 0, 0.25, 0.5, 0.75, 1
xg = [0; 0.25; 0.5; 0.75; 1.0];
Ng = length(xg);       % numero de nodos globales = 5

% Dirichlet en x=0 -> nodo global 1 fijo
% Incognitas: nodos globales 2..5
Nunk = Ng - 1;

% Map global node -> unknown index (0 si es Dirichlet)
gid2uid = zeros(Ng,1);
for g = 2:Ng
    gid2uid(g) = g-1;
end

% Inicializacion global
K = zeros(Nunk,Nunk);
F = zeros(Nunk,1);

%% --- Matriz elemental P2 (cerrada) ---
Ke = (1/(3*h))*[ 7  -8   1;
                -8  16  -8;
                 1  -8   7] ...
   - (h/30)*[ 4   2  -1;
              2  16   2;
             -1   2   4];

%% --- Cuadratura Gauss 2 puntos en [-1,1] ---
gp = [-1/sqrt(3); 1/sqrt(3)];
gw = [1; 1];

%% --- Conectividad de elementos (P2) ---
% Elemento 1: [0,0.5] con nodos (0,0.25,0.5) -> [1,2,3]
% Elemento 2: [0.5,1] con nodos (0.5,0.75,1) -> [3,4,5]
elem_conn = [1 2 3;
             3 4 5];

%% --- Ensamblaje elemento a elemento ---
for e = 1:n
    gnodes = elem_conn(e,:);      % ids globales (3 nodos)
    xL = xg(gnodes(1));
    xR = xg(gnodes(3));
    he = xR - xL;

    % --- Vector elemental fe: fe_a = ∫_{xL}^{xR} x * N_a(x) dx ---
    xmid = 0.5*(xL + xR);
    fe = zeros(3,1);

    for q = 1:2
        xi = gp(q);
        w  = gw(q);

        Nref = shapeP2(xi);           % funciones de forma en referencia (3x1)
        xq = xmid + 0.5*he*xi;        % mapeo a x
        dx = he/2;                    % jacobiano

        for a = 1:3
            fe(a) = fe(a) + w * (xq * Nref(a)) * dx;
        end
    end

    % --- Ensamblaje global con eliminacion del DOF Dirichlet ---
    for a = 1:3
        A = gnodes(a);
        IA = gid2uid(A);
        if IA == 0
            continue; % nodo Dirichlet (x=0)
        end

        % RHS
        F(IA) = F(IA) + fe(a);

        % Matriz
        for b = 1:3
            B = gnodes(b);
            IB = gid2uid(B);

            if IB == 0
                % Correccion por Dirichlet: -Ke(a,b)*u_D, pero u_D=0 -> no aporta
                continue;
            end

            K(IA,IB) = K(IA,IB) + Ke(a,b);
        end
    end
end

%% --- Resolver sistema K U = F (Gauss con pivoteo parcial) ---
U = gauss_pp(K,F);

%% --- Reconstruir solucion nodal completa (incluyendo u(0)=0) ---
u_nodes = zeros(Ng,1);
u_nodes(1) = 0;
for g = 2:Ng
    u_nodes(g) = U(gid2uid(g));
end

%% --- Solucion analitica (referencia) ---
u_exact_nodes = sin(xg)/cos(1) - xg;
err_nodes = abs(u_nodes - u_exact_nodes);

%% --- Mostrar K, F, U ---
fprintf('\n=== K global (P2, 2 elementos) ===\n');
print_matrix(K);

fprintf('\n=== F global (P2, 2 elementos) ===\n');
print_vector(F);

fprintf('\n=== U (incognitas en x=0.25,0.5,0.75,1) ===\n');
print_vector(U);

fprintf('\n=== Tabla nodal: x_i, u_h(x_i), u_exact(x_i), |error| ===\n');
fprintf(' i      x_i        u_h         u_exact        |error|\n');
fprintf('-----------------------------------------------------------\n');
for i = 1:Ng
    fprintf('%2d  %8.4f  %11.8f  %11.8f  %11.3e\n', i-1, xg(i), u_nodes(i), u_exact_nodes(i), err_nodes(i));
end



neval = 120;     % puntos por elemento para dibujar suave
x_plot = [];
u_plot = [];

for e = 1:n
    gnodes = elem_conn(e,:);
    xL = xg(gnodes(1));
    xR = xg(gnodes(3));
    he = xR - xL;

    % Valores nodales del elemento
    Ue = [u_nodes(gnodes(1)); u_nodes(gnodes(2)); u_nodes(gnodes(3))];

    xs = linspace(xL, xR, neval)';
    us = zeros(neval,1);

    for p = 1:neval
        x = xs(p);
        xi = (2*x - (xL + xR))/he;  % mapeo a [-1,1]

        Nref = shapeP2(xi);
        us(p) = Ue(1)*Nref(1) + Ue(2)*Nref(2) + Ue(3)*Nref(3);
    end

    % evitar duplicar el nodo compartido entre elementos
    if e > 1
        xs = xs(2:end);
        us = us(2:end);
    end

    x_plot = [x_plot; xs];
    u_plot = [u_plot; us];
end

%% --- Grafica: u_h continuo (P2) vs solucion exacta continua ---
x_fine = linspace(0,1,400)';
u_exact_fine = sin(x_fine)/cos(1) - x_fine;

figure;
plot(x_plot, u_plot, '-'); hold on;
plot(xg, u_nodes, 'o');
plot(x_fine, u_exact_fine, '-');
grid on;
xlabel('x');
ylabel('u(x)');
title('FEM P2 con 2 elementos: u_h(x) reconstruida vs u_{exact}(x)');
legend('u_h (P2 reconstruida)', 'nodos P2', 'u_{exact}(x)', 'Location', 'Best');

%% ===================== FUNCIONES AUXILIARES =====================

function N = shapeP2(xi)
    % Funciones de forma cuadraticas en [-1,1] con nodos en xi=-1,0,1
    N = zeros(3,1);
    N(1) = 0.5*xi*(xi-1);
    N(2) = 1 - xi^2;
    N(3) = 0.5*xi*(xi+1);
end

function x = gauss_pp(A,b)
    % Eliminacion de Gauss con pivoteo parcial (solo bucles)
    A = double(A);
    b = double(b);
    n = length(b);

    for k = 1:n-1
        piv = k;
        maxval = abs(A(k,k));
        for i = k+1:n
            if abs(A(i,k)) > maxval
                maxval = abs(A(i,k));
                piv = i;
            end
        end

        if piv ~= k
            tmp = A(k,:); A(k,:) = A(piv,:); A(piv,:) = tmp;
            tmp = b(k);   b(k)   = b(piv);   b(piv)   = tmp;
        end

        if A(k,k) == 0
            error('Pivote cero detectado.');
        end

        for i = k+1:n
            m = A(i,k)/A(k,k);
            A(i,k) = 0;
            for j = k+1:n
                A(i,j) = A(i,j) - m*A(k,j);
            end
            b(i) = b(i) - m*b(k);
        end
    end

    x = zeros(n,1);
    for i = n:-1:1
        s = 0;
        for j = i+1:n
            s = s + A(i,j)*x(j);
        end
        if A(i,i) == 0
            error('Pivote cero en sustitucion hacia atras.');
        end
        x(i) = (b(i) - s)/A(i,i);
    end
end

function print_matrix(M)
    [r,c] = size(M);
    for i = 1:r
        for j = 1:c
            fprintf('%14.8f', M(i,j));
        end
        fprintf('\n');
    end
end

function print_vector(v)
    for i = 1:length(v)
        fprintf('%14.8f\n', v(i));
    end
end
