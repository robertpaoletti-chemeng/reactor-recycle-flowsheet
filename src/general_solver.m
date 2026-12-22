clear; clc;

%% =========================================================
%% GENERALISED REACTOR-SEPARATOR-RECYCLE SOLVER
%% Unknown vector format:
%% x = [F2(1:Ns); F3(1:Ns); F4(1:Ns); xi(1:Nr)]
%% =========================================================

%% -------------------------
%% Problem definition
%% -------------------------
species = {'A','B','C','D'};
Ns = length(species);

% Stoichiometric matrix nu (species x reactions)
% Negative = consumed, Positive = produced
% R1: A + B -> C
% R2: A + C -> D
nu = [-1 -1;
      -1  0;
       1 -1;
       0  1];

Nr = size(nu,2);

% Fresh feed vector F1
F1 = [100; 150; 0; 0];

% Recycle ratios F4_i / F2_i
r = [0.90; 0.90; 0.80; 0.20];

%% -------------------------
%% Extra specification equations
%% These are the extra equations needed to close the system
%% General form:
%% E * x = g
%%
%% Here we use:
%% 1) conversion: xi1 + xi2 = 70
%% 2) selectivity: D2 - 0.5*C2 = 0
%% -------------------------

% total unknowns = 3*Ns + Nr
n_unknowns = 3*Ns + Nr;

E = zeros(Nr, n_unknowns);
g = zeros(Nr,1);

% Spec 1: conversion of A
% xi1 + xi2 = X_A*A1 = 70
E(1, 3*Ns + 1 : 3*Ns + Nr) = [1 1];
g(1) = 70;

% Spec 2: selectivity D2/C2 = 0.5  -> D2 - 0.5*C2 = 0
% F2 ordering is [A2 B2 C2 D2]
E(2, 4) = 1;      % D2
E(2, 3) = -0.5;   % C2
g(2) = 0;

%% -------------------------
%% Build and solve Ax = b
%% -------------------------
[A, b] = buildFlowsheetMatrix(F1, nu, r, E, g);

x = A \ b;

%% -------------------------
%% Extract results
%% -------------------------
F2 = x(1:Ns);
F3 = x(Ns+1:2*Ns);
F4 = x(2*Ns+1:3*Ns);
xi = x(3*Ns+1:end);

%% -------------------------
%% Display results
%% -------------------------
fprintf('Generalised flowsheet solution:\n\n');

fprintf('Stream 2:\n');
for i = 1:Ns
    fprintf('%s2 = %.3f mol/s\n', species{i}, F2(i));
end

fprintf('\nStream 3:\n');
for i = 1:Ns
    fprintf('%s3 = %.3f mol/s\n', species{i}, F3(i));
end

fprintf('\nStream 4:\n');
for i = 1:Ns
    fprintf('%s4 = %.3f mol/s\n', species{i}, F4(i));
end

fprintf('\nReaction extents:\n');
for j = 1:Nr
    fprintf('xi%d = %.3f mol/s\n', j, xi(j));
end

%% -------------------------
%% Checks
%% -------------------------
residual = A*x - b;

fprintf('\nChecks:\n');
fprintf('Max |A*x - b| = %.3e\n', max(abs(residual)));

if all(x >= -1e-10)
    fprintf('All solved values non-negative: PASS\n');
else
    fprintf('All solved values non-negative: FAIL\n');
end

%% Example extra checks for this case
fprintf('Selectivity D2/C2 = %.3f\n', F2(4)/F2(3));
fprintf('Conversion of A   = %.3f\n', sum(xi)/F1(1));

%% =========================================================
%% FUNCTION: Build matrix automatically
%% =========================================================
function [A, b] = buildFlowsheetMatrix(F1, nu, r, E, g)

    Ns = length(F1);      % number of species
    Nr = size(nu,2);      % number of reactions

    n_unknowns = 3*Ns + Nr;

    % Number of equations:
    % Ns reactor balances
    % Ns splitter balances
    % Ns recycle-ratio equations
    % size(E,1) extra specs
    n_eq = 3*Ns + size(E,1);

    A = zeros(n_eq, n_unknowns);
    b = zeros(n_eq, 1);

    row = 0;

    %% 1) Reactor balances
    % F2 = F1 + F4 + nu*xi
    % -> F2 - F4 - nu*xi = F1
    for i = 1:Ns
        row = row + 1;

        % F2 block
        A(row, i) = 1;

        % F4 block
        A(row, 2*Ns + i) = -1;

        % xi block
        A(row, 3*Ns + 1 : 3*Ns + Nr) = -nu(i,:);

        % RHS
        b(row) = F1(i);
    end

    %% 2) Splitter balances
    % F2 = F3 + F4
    % -> F2 - F3 - F4 = 0
    for i = 1:Ns
        row = row + 1;

        A(row, i) = 1;             % F2_i
        A(row, Ns + i) = -1;       % F3_i
        A(row, 2*Ns + i) = -1;     % F4_i
        b(row) = 0;
    end

    %% 3) Recycle ratio equations
    % F4_i = r_i * F2_i
    % -> -r_i*F2_i + F4_i = 0
    for i = 1:Ns
        row = row + 1;

        A(row, i) = -r(i);         % F2_i
        A(row, 2*Ns + i) = 1;      % F4_i
        b(row) = 0;
    end

    %% 4) Extra specification equations
    % E*x = g
    for k = 1:size(E,1)
        row = row + 1;
        A(row,:) = E(k,:);
        b(row) = g(k);
    end
end