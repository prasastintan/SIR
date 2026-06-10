clc
clear
close all

tic

%% READ DATA
X = readmatrix('SIR.csv');

index = [816   906   127   912   631    98   278   544   951   958   157 ...
         961   947   480   790   140   416   902   779   943   644    35 ...
         832   914   664   740   725   383   638   167   686    31   269 ...
         45    94   796   671   306   916    34   422   367   735   762 ...
         179   469   426   617   677   719   263   646   622   155   113 ...
         472   907   322   552   211   707   240   476   656   835   898 ...
         512   130   986   940   783   237   757   226   862   325   182 ...
         233   569   437   324   765   538   505   842   262   693   689 ...
         348   518    70    50   483   708   848   118   515   425    11 ...
         305   147];

index = sort(index);

S_sparse = X(index, 1);
I_sparse = X(index, 2);
R_sparse = X(index, 3);

% Waktu dalam satuan kontinu (dt = 1e-2 * 10 per step)
dt = 1e-1;
t_sparse = index' * dt;   % ukuran [n x 1]

n = length(t_sparse);

%% Visualisasi data sparse
figure
plot(t_sparse, [S_sparse, I_sparse, R_sparse], 'o-')
legend('S','I','R')
title('Data Sparse Random (tanpa interpolasi)')
xlabel('t'), ylabel('Populasi')

%% Turunan numerik non-uniform centered difference
% Formula: f'(t_i) = [h1^2*f(i+1) + (h2^2-h1^2)*f(i) - h2^2*f(i-1)]
%                    / [h1 * h2 * (h1 + h2)]
% di mana h1 = t(i)-t(i-1), h2 = t(i+1)-t(i)

dS = zeros(n, 1);
dI = zeros(n, 1);
dR = zeros(n, 1);

for i = 2 : n-1
    h1 = t_sparse(i)   - t_sparse(i-1);   % jeda kiri
    h2 = t_sparse(i+1) - t_sparse(i);     % jeda kanan

    dS(i) = (h1^2 * S_sparse(i+1) + (h2^2 - h1^2) * S_sparse(i) - h2^2 * S_sparse(i-1)) ...
            / (h1 * h2 * (h1 + h2));

    dI(i) = (h1^2 * I_sparse(i+1) + (h2^2 - h1^2) * I_sparse(i) - h2^2 * I_sparse(i-1)) ...
            / (h1 * h2 * (h1 + h2));

    dR(i) = (h1^2 * R_sparse(i+1) + (h2^2 - h1^2) * R_sparse(i) - h2^2 * R_sparse(i-1)) ...
            / (h1 * h2 * (h1 + h2));
end

% Buang titik ujung (i=1 dan i=n) karena tidak punya dua tetangga
S = S_sparse(2:end-1);
I = I_sparse(2:end-1);
R = R_sparse(2:end-1);
dS = dS(2:end-1);
dI = dI(2:end-1);
dR = dR(2:end-1);

%% ESTIMASI BETA DARI dS/dt = -beta*S*I

X_beta = -(S.*I/1000);

beta = X_beta \ dS;

%% ESTIMASI GAMMA DARI dR/dt = gamma*I

X_gamma = I;

gamma = X_gamma \ dR;


%% Tampilkan hasil
fprintf('Hasil Estimasi Parameter (Sparse Random, tanpa interpolasi)\n')
fprintf('beta  estimasi = %.5f\n', beta)
fprintf('beta  true     = %.5f\n\n', 0.4)
fprintf('gamma estimasi = %.5f\n', gamma)
fprintf('gamma true     = %.5f\n\n', 0.04)

toc