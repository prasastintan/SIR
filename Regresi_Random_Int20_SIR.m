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