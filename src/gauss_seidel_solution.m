% Assignment 2 part 3 - Iterative MATLAB Solution of the Reactor/Separator/Recycle System Using the Gauss–Seidel Method
clear; clc;

%% Inputs
A1  = 100;
B1  = 150;
X_A = 0.70;
S   = 0.50;

r_A = 0.90;
r_B = 0.90;
r_C = 0.80;
r_D = 0.20;

tol = 1e-8;
max_iter = 100;

%% Reduced linear system for Gauss-Seidel
% Unknown vector:
% z = [xi1; xi2]

beta = (1 - r_C) / ((1 - r_D) * S);

A_gs = [1  1;
        1 -(1 + beta)];

b_gs = [X_A*A1;
        0];

%% Solve reduced system using user-defined Gauss-Seidel
z = assignment2_gaussSeidel(A_gs, b_gs, tol, max_iter);

xi1 = z(1);
xi2 = z(2);

%% Calculate remaining variables
D2 = xi2 / (1 - r_D);
D4 = r_D * D2;
D3 = D2 - D4;

C2 = D2 / S;
C4 = r_C * C2;
C3 = C2 - C4;

A2 = (A1 - xi1 - xi2) / (1 - r_A);
A4 = r_A * A2;
A3 = A2 - A4;

B2 = (B1 - xi1) / (1 - r_B);
B4 = r_B * B2;
B3 = B2 - B4;

%% Collect full solution vector
x = [A2; B2; C2; D2; A3; B3; C3; D3; A4; B4; C4; D4; xi1; xi2];

%% Display results
fprintf('Solved stream flowrates and reaction extents using Gauss-Seidel:\n\n');
fprintf('A2  = %.3f mol/s\n', A2);
fprintf('B2  = %.3f mol/s\n', B2);
fprintf('C2  = %.3f mol/s\n', C2);
fprintf('D2  = %.3f mol/s\n', D2);
fprintf('A3  = %.3f mol/s\n', A3);
fprintf('B3  = %.3f mol/s\n', B3);
fprintf('C3  = %.3f mol/s\n', C3);
fprintf('D3  = %.3f mol/s\n', D3);
fprintf('A4  = %.3f mol/s\n', A4);
fprintf('B4  = %.3f mol/s\n', B4);
fprintf('C4  = %.3f mol/s\n', C4);
fprintf('D4  = %.3f mol/s\n', D4);
fprintf('xi1 = %.3f mol/s\n', xi1);
fprintf('xi2 = %.3f mol/s\n', xi2);

%% Checks
fprintf('\nChecks:\n');
fprintf('Selectivity D2/C2       = %.3f\n', D2/C2);
fprintf('Target selectivity      = %.3f\n', S);
fprintf('Conversion (xi1+xi2)/A1 = %.3f\n', (xi1+xi2)/A1);
fprintf('Target conversion       = %.3f\n', X_A);

if all(x >= 0)
    fprintf('All solved values are non-negative: PASS\n');
else
    fprintf('All solved values are non-negative: FAIL\n');
end

%% Residual check (verifying Ax = b)

A_full = [
     1    0    0    0    0    0    0    0   -1    0    0    0    1    1;
     0    1    0    0    0    0    0    0    0   -1    0    0    1    0;
     0    0    1    0    0    0    0    0    0    0   -1    0   -1    1;
     0    0    0    1    0    0    0    0    0    0    0   -1    0   -1;
     1    0    0    0   -1    0    0    0   -1    0    0    0    0    0;
     0    1    0    0    0   -1    0    0    0   -1    0    0    0    0;
     0    0    1    0    0    0   -1    0    0    0   -1    0    0    0;
     0    0    0    1    0    0    0   -1    0    0    0   -1    0    0;
     0    0    0    0    0    0    0    0    0    0    0    0    1    1;
     0    0   -S    1    0    0    0    0    0    0    0    0    0    0;
    -r_A  0    0    0    0    0    0    0    1    0    0    0    0    0;
     0   -r_B  0    0    0    0    0    0    0    1    0    0    0    0;
     0    0   -r_C  0    0    0    0    0    0    0    1    0    0    0;
     0    0    0   -r_D  0    0    0    0    0    0    0    1    0    0
];

b_full = [A1; B1; 0; 0; 0; 0; 0; 0; X_A*A1; 0; 0; 0; 0; 0];

residual = A_full*x - b_full;

fprintf('Max |A*x - b|           = %.3e\n', max(abs(residual)));

%% User-defined Gauss-Seidel function
function x = assignment2_gaussSeidel(A, b, tol, max_iter)
    n = length(b);
    x = zeros(n,1);

    for iter = 1:max_iter
        x_new = x;

        for i = 1:n
            sum1 = A(i,1:i-1) * x_new(1:i-1);
            sum2 = A(i,i+1:n) * x(i+1:n);
            x_new(i) = (b(i) - sum1 - sum2) / A(i,i);
        end

        if norm(x_new - x, inf) < tol
            fprintf('Converged after %d iterations.\n', iter);
            x = x_new;
            return
        end

        x = x_new;
    end

    fprintf('Maximum iterations reached without full convergence.\n');
end