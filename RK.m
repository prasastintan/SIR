clc
clear
close all

%% Runge Kutta - SIR Model
beta = 0.4; 
gamma = 0.04;

m = 100;        % pembagi interval
dt = 1/m;       % ukuran langkah waktu
a = 0;
b = 100;        % rentang waktu sesuai grafik (0 s/d 100)
tspan = a:dt:b;

% Kondisi awal
N = 1000;       % total populasi
w = [997, 3, 0];  % [S(0), I(0), R(0)]

u = zeros(size(tspan, 2), 3);
tic

i = 1;
u(i, :) = w;

for t = tspan(2:end)
    K1 = dt * problem_time(t,        w,   beta, gamma,       N);
    K2 = dt * problem_time(t + dt/2, w + K1/2, beta, gamma,  N);
    K3 = dt * problem_time(t + dt/2, w + K2/2, beta, gamma,  N);
    K4 = dt * problem_time(t + dt,   w + K3, beta, gamma,    N);
    w = w + (K1 + 2*K2 + 2*K3 + K4) / 6;
    i = i + 1;
    u(i, :) = w;
end

toc

% Plot hasil (setiap 10 titik sekali)
idx = 1:10:size(tspan, 2);
figure
plot(tspan(idx), u(idx, 1), 'b', 'LineWidth', 2)   % S - biru
hold on
plot(tspan(idx), u(idx, 2), 'r', 'LineWidth', 2)   % I - merah
plot(tspan(idx), u(idx, 3), 'g', 'LineWidth', 2)   % R - hijau
legend('S (Susceptible)', 'I (Infected)', 'R (Recovered)')
xlabel('t/d', 'Interpreter', 'none')
ylabel('Jumlah Individu')
title('SIR Model - Runge-Kutta Orde 4')
grid on

% Simpan ke CSV
writematrix(u(idx, :), 'SIR.csv', 'Delimiter', ';');

