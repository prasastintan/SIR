clc
clear
close all

tic

%% BACA DATA
X = readmatrix('SIR.csv');

S_sparse = X(1:10:end,1);
I_sparse = X(1:10:end,2);
R_sparse = X(1:10:end,3);

figure
plot([S_sparse I_sparse R_sparse])
legend('S','I','R')
title('Data')

%% INTERPOLASI
t_sparse = (1:10:size(X,1))';
t_fine = (1:size(X,1))';

S = spline(t_sparse, S_sparse, t_fine);
I = spline(t_sparse, I_sparse, t_fine);
R = spline(t_sparse, R_sparse, t_fine);

figure
plot(t_fine, [S I R])
legend('S','I','R')
title('Data Setelah Interpolasi')

%% LEVENBERG-MARQUARDT
options = optimoptions('fsolve', ...
    'Algorithm', 'levenberg-marquardt', ...
    'Display', 'iter');

bg0 = [0 0];

[bg, fval, exitflag, output, jacobian] = ...
    fsolve(@Function10_unifint, bg0, options, S, I, R);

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

function F = Function10_unifint(bg, S, I, R) 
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


