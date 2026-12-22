% Assignment 2 part 4 - Feasibility Analysis of the Reactor/Separator/Recycle System
clear; clc; close all;

%% Fixed inputs
A1  = 100;
B1  = 150;

r_A = 0.90;
r_B = 0.90;
r_C = 0.80;
r_D = 0.20;

%% Range of values to test
X_A_vals = 0.10:0.02:1.50;      % conversion range
S_vals   = 0.01:0.05:5.00;      % selectivity range

%% Storage
feasible = zeros(length(S_vals), length(X_A_vals));
min_flow = zeros(length(S_vals), length(X_A_vals));

%% Loop over all test cases
for i = 1:length(S_vals)
    for j = 1:length(X_A_vals)

        X_A = X_A_vals(j);
        S   = S_vals(i);

        % Build full 14x14 system
        A = [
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

        b = [A1; B1; 0; 0; 0; 0; 0; 0; X_A*A1; 0; 0; 0; 0; 0];

        % Solve
        x = A\b;

        % Store smallest value
        min_flow(i,j) = min(x);

        % Feasibility check
        if all(x >= -1e-10)
            feasible(i,j) = 1;
        else
            feasible(i,j) = 0;
        end

    end
end

%% Plot feasible / infeasible region
figure;
imagesc(X_A_vals, S_vals, feasible);
set(gca,'YDir','normal');
xlabel('Conversion, X_A');
ylabel('Selectivity, S');
title('Feasible solution region');
colorbar;

%% Print summary
num_feasible = sum(feasible(:));
num_total = numel(feasible);

fprintf('Total cases tested   = %d\n', num_total);
fprintf('Feasible cases       = %d\n', num_feasible);
fprintf('Infeasible cases     = %d\n', num_total - num_feasible);

%% Example: show boundary cases
[row, col] = find(feasible == 0, 1);
if ~isempty(row)
    fprintf('\nExample infeasible case:\n');
    fprintf('X_A = %.3f, S = %.3f\n', X_A_vals(col), S_vals(row));
    fprintf('Minimum solved value = %.3f\n', min_flow(row,col));
end