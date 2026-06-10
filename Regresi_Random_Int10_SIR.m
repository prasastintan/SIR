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

S_sparse = X(index,1);
I_sparse = X(index,2);
R_sparse = X(index,3);

t_sparse = (index)';

%% INTERPOLASI CUBIC SPLINE
t_fine = (1:size(X,1))';
S = spline(t_sparse, S_sparse, t_fine);
I = spline(t_sparse, I_sparse, t_fine);
R = spline(t_sparse, R_sparse, t_fine);
dt = 10*1e-2; % karena ambil tiap 10 step, dt = 10 * 1e-2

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