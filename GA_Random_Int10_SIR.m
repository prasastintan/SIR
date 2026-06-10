clc
clear
close all

tic

%% BACA DATA SPARSE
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
        F        = Function10_randint(bg, S, I, R);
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

function F = Function10_randint(bg, S, I, R, index) % sama kayak 20%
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


