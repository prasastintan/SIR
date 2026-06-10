clc
clear
close all

tic

%% Baca data SIR
X = readmatrix('SIR.csv');

S = X(1:5:end,1);
I = X(1:5:end,2);
R = X(1:5:end,3);

figure
plot([S I R])


%% LM

options = optimoptions('fsolve', ...
                       'Algorithm', 'levenberg-marquardt', ...
                       'Display', 'iter')

bg = [0 0]; % beta, gamma
[bg, fval, exitflag, output, jacobian] = fsolve(@Function20, bg, options, S, I, R);

%% HASIL
fprintf('beta estimasi  = %.5f\n', bg(1))
fprintf('beta true      = %.5f\n\n', 0.4)

fprintf('gamma estimasi = %.5f\n', bg(2))
fprintf('gamma true     = %.5f\n', 0.04)

%% Prediksi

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
        K1 = dt*problem_time2(t, w, beta, gamma);
        K2 = dt*problem_time2(t+dt/2, w+K1/2, beta, gamma);
        K3 = dt*problem_time2(t+dt/2, w+K2/2, beta, gamma);
        K4 = dt*problem_time2(t+dt, w+K3, beta, gamma);
        w = w + (K1 + 2*K2 + 2*K3 + K4)/6;
    
        i = i + 1;
        u(i, :) = w;
    end
    
    u = u(1:50:end, :);

figure
plot([S I R])
hold on
plot(u)

toc