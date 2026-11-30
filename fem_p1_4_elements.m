% FINITE ELEMENT METHOD - P1 linear elements, n = 4
% Academic project: Advanced Numerical Methods (UNED)
% Preserves original variables, numerical methods and console output.

clear; clc; close all;

%% === PARAMETROS ===
n = 4;          % numero de elementos (pon 4 para (a), 8 para (b))
h = 1/n;

% Nodos globales
x = (0:n)' * h;

% Incognitas: U1..Un (u(0)=0 fijo)
N = n;

% Inicializacion
K = zeros(N,N);
F = zeros(N,1);

%% === MATRIZ ELEMENTAL (uniforme) ===
Ke = (1/h)*[ 1 -1; -1  1 ] - (h/6)*[ 2 1; 1 2 ];

%% === ENSAMBLAJE GLOBAL DE K Y F ===
for e = 1:n
    % Elemento e: [a,b] = [x_{e-1}, x_e]
    a = (e-1)*h;
    b = e*h;

    % Vector elemental exacto:
    % fe = [∫_a^b x*(b-x)/h dx ; ∫_a^b x*(x-a)/h dx]
    f1 = (-a^2)/3 + (a*b)/6 + (b^2)/6;
    f2 = (-a^2)/6 - (a*b)/6 + (b^2)/3;
    fe = [f1; f2];

    % Nodos globales del elemento (indices 0..n)
    nodes = [e-1, e];

    % Ensamblaje
    for alpha = 1:2
        A = nodes(alpha);

        % si A=0 (Dirichlet u(0)=0), no hay ecuacion/DOF en el sistema
        if A == 0
            continue;
        end

        I = A; % mapeo nodo global 1..n -> indice 1..n

        % sumar al RHS
        F(I) = F(I) + fe(alpha);

        % sumar a la matriz
        for beta = 1:2
            B = nodes(beta);

            if B == 0
                % contribucion por Dirichlet: -Ke(alpha,beta)*u(0)
                % pero u(0)=0 => no aporta nada
                continue;
            end

            J = B;
            K(I,J) = K(I,J) + Ke(alpha,beta);
        end
    end
end

%% === RESOLVER KU=F (Gauss con pivoteo parcial) ===
U = gauss_pp(K,F);

%% === SOLUCION NODAL COMPLETA u_h EN TODOS LOS NODOS (incluye u(0)=0) ===
u_nodes = zeros(n+1,1);
u_nodes(1) = 0;
u_nodes(2:end) = U;

%% === SOLUCION ANALITICA EN NODOS ===
u_exact_nodes = sin(x)/cos(1) - x;

%% === ERROR EN NODOS ===
err_nodes = abs(u_nodes - u_exact_nodes);

%% === MOSTRAR K, F, U EN CONSOLA (TABLAS) ===
fprintf('\n=== MATRIZ GLOBAL K (dimension %d x %d) ===\n', N, N);
print_matrix(K);

fprintf('\n=== VECTOR GLOBAL F (dimension %d) ===\n', N);
print_vector(F);

fprintf('\n=== SOLUCION NODAL U (incognitas U1..Un) ===\n');
print_vector(U);

%% === TABLA: x_i, u_h(x_i), u_exact(x_i), error ===
fprintf('\n=== TABLA NODAL ===\n');
fprintf('   i        x_i        u_h(x_i)      u_exact(x_i)        |error|\n');
fprintf('---------------------------------------------------------------------\n');
for i = 1:(n+1)
    fprintf('%4d   %10.6f   %12.8f   %12.8f   %12.6e\n', ...
        i-1, x(i), u_nodes(i), u_exact_nodes(i), err_nodes(i));
end

%% === GRAFICA: u en los nodos vs solucion analitica en los nodos ===
% Malla fina para la solucion analitica
x_fine = linspace(0,1,200)';
u_exact_fine = sin(x_fine)/cos(1) - x_fine;

figure;
plot(x, u_nodes, '-o'); hold on;
plot(x_fine, u_exact_fine, '-');
grid on;
xlabel('x');
ylabel('u(x)');
title(sprintf('Comparacion FEM vs solucion exacta (n=%d)', n));
legend('u_h (FEM en nodos)', 'u_{exact}(x)', 'Location', 'Best');

%% ========================= FUNCIONES AUXILIARES =========================
function x = gauss_pp(A,b)
    % Eliminacion de Gauss con pivoteo parcial
    A = double(A);
    b = double(b);
    n = length(b);

    for k = 1:n-1
        % pivote
        piv = k;
        maxval = abs(A(k,k));
        for i = k+1:n
            if abs(A(i,k)) > maxval
                maxval = abs(A(i,k));
                piv = i;
            end
        end

        % intercambio filas
        if piv ~= k
            tmp = A(k,:); A(k,:) = A(piv,:); A(piv,:) = tmp;
            tmp = b(k);   b(k)   = b(piv);   b(piv)   = tmp;
        end

        % eliminacion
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

    % sustitucion hacia atras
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
