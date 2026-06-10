clc
clear
close all

%% Baca data lengkap
X = readmatrix('SIR.csv');

t = (1:length(X))';

S_full = X(:,1);
I_full = X(:,2);
R_full = X(:,3);

%% Sparse 10% (ambil tiap 10 data)
idx10 = 1:10:length(t);

t10 = t(idx10);
S10 = S_full(idx10);
I10 = I_full(idx10);
R10 = R_full(idx10);

%% Sparse 20% (ambil tiap 5 data)
idx20 = 1:5:length(t);

t20 = t(idx20);
S20 = S_full(idx20);
I20 = I_full(idx20);
R20 = R_full(idx20);

%% ===== PLOT =====
figure

% Data lengkap
plot(t, S_full, 'b-', 'LineWidth',1.5)
hold on
plot(t, I_full, 'r-', 'LineWidth',1.5)
plot(t, R_full, 'g-', 'LineWidth',1.5)

% Sparse 10%
plot(t10, S10, 'bo')
plot(t10, I10, 'ro')
plot(t10, R10, 'go')

% Sparse 20%
plot(t20, S20, 'b*')
plot(t20, I20, 'r*')
plot(t20, R20, 'g*')

legend('S lengkap','I lengkap','R lengkap',...
       'S 10%','I 10%','R 10%',...
       'S 20%','I 20%','R 20%')

title('Perbandingan Data Lengkap, Sparse 10%, dan 20% (SIR)')
xlabel('t')
ylabel('Populasi')
grid on