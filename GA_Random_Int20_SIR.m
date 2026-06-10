clc
clear
close all

tic


%% BACA DATA SPARSE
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

%% PLOT

figure
plot([S_sparse I_sparse R_sparse])
legend('S','I','R')
title('Data SIR Sparse')

%% INTERPOLASI CUBIC SPLINE
t_fine = (1:size(X,1))';

S = spline(t_sparse, S_sparse, t_fine);
I = spline(t_sparse, I_sparse, t_fine);
R = spline(t_sparse, R_sparse, t_fine);

figure
plot(t_fine, [S I R])
legend('S','I','R')
title('Data setelah Interpolasi')

%% PARAMETER GA (TETAP)
max_beta  = 1;
max_gamma = 0.1;

n = 50;
N = 50;

%% INISIALISASI
pop = createPopulation(n, max_beta, max_gamma);
pop = fitnessEval(pop, n, S, I, R);
pop = sortrows(pop, 3);

fprintf('Generasi 0 (Inisial): fitness terbaik = %.6f\n', pop(1,3))

%% LOOP GA
stagnasi     = 0;
max_stagnasi = 10;
best_prev    = pop(1,3);

for g = 1:N

    popc = crossover(pop, n, max_beta, max_gamma);
    popc = fitnessEval(popc, n, S, I, R);

    popm = mutation(popc, n, g);
    popm = fitnessEval(popm, n, S, I, R);

    popAll = [pop; popc; popm];
    popAll = sortrows(popAll, 3);
    popAll = unique(popAll, 'rows');
    popAll = sortrows(popAll, 3);

    pop = popAll(1:n, :);

    fprintf('Generasi %d: fitness terbaik = %.6f | beta=%.6f | gamma=%.6f\n', ...
        g, pop(1,3), pop(1,1), pop(1,2))

    if abs(pop(1,3) - best_prev) < 1e-6
        stagnasi = stagnasi + 1;
    else
        stagnasi = 0;
    end

    best_prev = pop(1,3);

    if stagnasi >= max_stagnasi
        fprintf('\nKonvergen di generasi %d\n', g)
        break
    end
end

%% Hasil terbaik
best = pop(1,:);
fprintf('\nbeta estimasi  = %.5f\n', best(1))
fprintf('beta true      = %.5f\n\n', 0.4)
fprintf('gamma estimasi = %.5f\n', best(2))
fprintf('gamma true     = %.5f\n', 0.04)


%% FUNGSI (TIDAK DIUBAH)
function pop = createPopulation(n, max_beta, max_gamma)
    pop      = rand(n, 2);
    pop(:,1) = pop(:,1) * max_beta;
    pop(:,2) = pop(:,2) * max_gamma;
    pop(:,3) = zeros(n, 1);
end

function pop = fitnessEval(pop, n, S, I, R)
    for k = 1:n
        bg       = pop(k,1:2);
        F        = Function20_randint(bg, S, I, R);
        pop(k,3) = norm(F);
    end
end

function popc = crossover(pop, n, max_beta, max_gamma)
    popc  = pop;
    alpha = 0.5;

    for i = 1:n
        a = randi(n);
        b = randi(n);

        for j = 1:2
            low  = min(pop(a,j), pop(b,j));
            high = max(pop(a,j), pop(b,j));
            r    = high - low;
            popc(i,j) = low - alpha*r + rand*(r*(1+2*alpha));
        end

        popc(i,1) = max(1e-6, min(max_beta,  popc(i,1)));
        popc(i,2) = max(1e-6, min(max_gamma, popc(i,2)));
        popc(i,3) = 0;
    end
end

function popm = mutation(popc, n, g)
    popm = popc;

    for i = 1:n
        for j = 1:2
            popm(i,j) = popm(i,j) + 0.2*(rand-0.5) * popm(i,j);
        end
        popm(i,3) = 0;
    end
end

function F = Function20_randint(bg, S, I, R) 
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