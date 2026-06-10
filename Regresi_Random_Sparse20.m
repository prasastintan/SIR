clc
clear
close all

tic

%% READ DATA
X = readmatrix('SIR.csv');

index = [796   312   529   166   601   262   651   686   743   447    84   227 ...   
         904   151   816   531   982    77   436   105   944     5   759   800 ...  
         849   83   390   254   779   420   885   177   256   141   132   840 ...   
         560   986   140   821   598   337   493   385    73   230   118   176 ...   
         229   398   48   858   897   466   464   320   851   349   985   735 ...  
         367   228   380    91   124   882   894   538    56   219   329   764 ...    
         15    40   157     602   677   599   417   505   273   994   174   631 ...   
         169   338   573   714    75   848   707   443   397   406   278   461 ...  
         463   740   718   582    342   731   480   315   843   785   959   557 ...   
         525   186   269   972   205   750   173   201   152   202   958   275 ...  
         814   379   163   795   860   883    98   226   357   519   953   893 ...  
         619   193   102   257   276   941   439    74   874   689    26   797 ...  
         626   419   495   203   392   962   948   910   197   415   999   575 ...  
         335   311   833    32   745   768   668   976   220   281   568   114 ...  
         997    89   544   411   646   593   748   736   865   576   879   859 ...  
         611   830   394   741   499   922   701   656   469   149   195   719 ...   
         24   396   136   789   574   403   880   951    547];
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