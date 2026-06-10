clc
clear
close all

tic

%% READ DATA
X = readmatrix('SIR.csv');
S_sparse = X(1:10:end,1);
I_sparse = X(1:10:end,2);
R_sparse = X(1:10:end,3);

t_sparse = (1:10:size(X,1))';

%% INTERPOLASI CUBIC SPLINE
t_fine = (1:size(X,1))';
S = spline(t_sparse, S_sparse, t_fine);
I = spline(t_sparse, I_sparse, t_fine);
R = spline(t_sparse, R_sparse, t_fine);
dt = 10*1e-2; % balik saat data lengkap

figure
plot(t_fine, [S I R])
legend('S','I','R')
title('Data setelah Interpolasi Cubic Spline')

%% Turunan (central difference)
dS = (S(3:end) - S(1:end-2)) / (2*dt);
dI = (I(3:end) - I(1:end-2)) / (2*dt);
dR = (R(3:end) - R(1:end-2)) / (2*dt);

% Menyamakan panjang data agar sama dengan data turunan
S = S(2:end-1);
I = I(2:end-1);
R = R(2:end-1);

%% ESTIMASI BETA DARI dS/dt = -beta*S*I

X_beta = -(S.*I/1000);

beta = X_beta \ dS;

%% ESTIMASI GAMMA DARI dR/dt = gamma*I

X_gamma = I;

gamma = X_gamma \ dR;

%% Tampilkan hasil
fprintf('Hasil Estimasi Parameter\n')
fprintf('beta  estimasi = %.5f\n', beta)
fprintf('beta  true     = %.5f\n\n', 0.4)
fprintf('gamma estimasi = %.5f\n', gamma)
fprintf('gamma true     = %.5f\n\n', 0.04)

toc