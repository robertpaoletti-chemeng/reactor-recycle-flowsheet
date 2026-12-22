% Assignment 2 part 1 - Direct MATLAB solution of reactor/separator/recycle system
clear; clc;

%% Inputs
A1  = 100;     % mol/s
B1  = 150;     % mol/s
X_A = 0.70;    % overall conversion of A
S   = 0.50;    % selectivity = D2/C2

r_A = 0.90;    % A4/A2
r_B = 0.90;    % B4/B2
r_C = 0.80;    % C4/C2
r_D = 0.20;    % D4/D2

%% Unknown vector order
% x = [A2 B2 C2 D2 A3 B3 C3 D3 A4 B4 C4 D4 xi1 xi2]^T

%% Coefficient matrix A
A = [
     1    0    0    0    0    0    0    0   -1    0    0    0    1    1;   % A balance
     0    1    0    0    0    0    0    0    0   -1    0    0    1    0;   % B balance
     0    0    1    0    0    0    0    0    0    0   -1    0   -1    1;   % C balance
     0    0    0    1    0    0    0    0    0    0    0   -1    0   -1;   % D balance
     1    0    0    0   -1    0    0    0   -1    0    0    0    0    0;   % A split
     0    1    0    0    0   -1    0    0    0   -1    0    0    0    0;   % B split
     0    0    1    0    0    0   -1    0    0    0   -1    0    0    0;   % C split
     0    0    0    1    0    0    0   -1    0    0    0   -1    0    0;   % D split
     0    0    0    0    0    0    0    0    0    0    0    0    1    1;   % conversion
     0    0   -S    1    0    0    0    0    0    0    0    0    0    0;   % selectivity
    -r_A  0    0    0    0    0    0    0    1    0    0    0    0    0;   % recycle A
     0   -r_B  0    0    0    0    0    0    0    1    0    0    0    0;   % recycle B
     0    0   -r_C  0    0    0    0    0    0    0    1    0    0    0;   % recycle C
     0    0    0   -r_D  0    0    0    0    0    0    0    1    0    0    % recycle D
    ];

%% Right-hand-side vector b
b = [
     A1;
     B1;
     0;
     0;
     0;
     0;
     0;
     0;
     X_A*A1;
     0;
     0;
     0;
     0;
     0
    ];

%% Solve the linear system
x = A\b;

%% Assign results
A2  = x(1);   B2  = x(2);   C2  = x(3);   D2  = x(4);
A3  = x(5);   B3  = x(6);   C3  = x(7);   D3  = x(8);
A4  = x(9);   B4  = x(10);  C4  = x(11);  D4  = x(12);
xi1 = x(13);  xi2 = x(14);

%% Display results
fprintf('Solved stream flowrates and reaction extents:\n\n');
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
residual = A*x - b;

fprintf('\nChecks:\n');
fprintf('Selectivity D2/C2       = %.3f\n', D2/C2);
fprintf('Target selectivity      = %.3f\n', S);
fprintf('Conversion (xi1+xi2)/A1 = %.3f\n', (xi1+xi2)/A1);
fprintf('Target conversion       = %.3f\n', X_A);
fprintf('Max |A*x - b|           = %.3e\n', max(abs(residual)));

if all(x >= 0)
    fprintf('All solved values are non-negative: PASS\n');
else
    fprintf('All solved values are non-negative: FAIL\n');
end