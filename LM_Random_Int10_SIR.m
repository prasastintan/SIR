clc
clear
close all

tic

%% BACA DATA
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
    fsolve(@Function10_randint, bg0, options, S, I, R);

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

u = u(1:100:end,:);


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
    




