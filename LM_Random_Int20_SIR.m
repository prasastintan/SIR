clc
clear
close all

tic 

%% BACA DATA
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

figure
plot([S_sparse I_sparse R_sparse])
legend('S','I','R')
title('Data')

%% INTERPOLASI
t_fine = (1:size(X,1))';

S = spline(t_sparse, S_sparse, t_fine);
I = spline(t_sparse, I_sparse, t_fine);
R = spline(t_sparse, R_sparse, t_fine);

figure
plot(t_fine, [S I R])
legend('S','I','R')
title('Data setelah Interpolasi Cubic Spline')


%% LEVENBERG-MARQUARDT
options = optimoptions('fsolve', ...
    'Algorithm', 'levenberg-marquardt', ...
    'Display', 'iter');

bg0 = [0 0];

[bg, fval, exitflag, output, jacobian] = ...
    fsolve(@Function20_randint, bg0, options, S, I, R);

%% HASIL
fprintf('beta estimasi  = %.5f\n', bg(1))
fprintf('beta true      = %.5f\n\n', 0.4)

fprintf('gamma estimasi = %.5f\n', bg(2))
fprintf('gamma true     = %.5f\n', 0.04)

%% PREDIKSI MODEL
beta  = bg(1);
gamma = bg(2);

m = 100;
dt = 1/m;

a = 0;
b = 100;
tspan = a:dt:b;

w = [997 3 0];

u = zeros(size(tspan,2), 3);
i = 1;
u(i,:) = w;

for t = tspan(2:end)
    K1 = dt*problem_time2(t, w, beta, gamma);
    K2 = dt*problem_time2(t+dt/2, w+K1/2, beta, gamma);
    K3 = dt*problem_time2(t+dt/2, w+K2/2, beta, gamma);
    K4 = dt*problem_time2(t+dt, w+K3, beta, gamma);

    w = w + (K1 + 2*K2 + 2*K3 + K4)/6;

    i = i + 1;
    u(i,:) = w;
end

u = u(1:50:end,:);


function F = Function20_randint(bg, S, I, R, index) 
    beta = bg(1);
    gamma = bg(2);
    
    % Runge Kutta
    m = 100; % [0,1] dibagi m
    dt = 1/m; % dt
    
    a = 0;
    b = 100;
    tspan = a:dt:b;
    
    w = [997 3 0];
    
    u = zeros(size(tspan,2), 3);
    
    i = 1;
    u(i, :) = w;
    for t = tspan(2:end)
        % t
        K1 = dt*problem_time2(t, w, beta, gamma);
        K2 = dt*problem_time2(t+dt/2, w+K1/2, beta, gamma);
        K3 = dt*problem_time2(t+dt/2, w+K2/2, beta, gamma);
        K4 = dt*problem_time2(t+dt, w+K3, beta, gamma);
        w = w + (K1 + 2*K2 + 2*K3 + K4)/6;
    
        i = i + 1;
        u(i, :) = w;
    end
    
    u = u(1:10:end, :);

    % Sistem
    F = [u(:,1)-S;
         u(:,2)-I;
         u(:,3)-R];
end

toc
