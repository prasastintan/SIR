clc
clear
close all

tic

%% Baca data SIR
X = readmatrix('SIR.csv', 'Delimiter', ';');
S = X(1:10:end,1);
I = X(1:10:end,2);
R = X(1:10:end,3);
dt = 1e-2; 

figure
plot([S I R])
legend('S', 'I', 'R')
title('Data SIR')

%% Parameter GA
max_beta  = 1;
max_gamma = 0.1;
n         = 50; % indiv dalam populasi
N         = 50; % generasi

%% Inisialisasi populasi
pop = createPopulation(n, max_beta, max_gamma);
pop = fitnessEval(pop, n, S, I, R, dt);
pop = sortrows(pop, 3); % urutin fitness terkecil ke terbesar
fprintf('Generasi 0 (Inisial): fitness terbaik = %.6f\n', pop(1,3))

%% Loop generasi
stagnasi     = 0; % penghitung berapa kali berturut-turut GA tidak menemukan better solution
max_stagnasi = 10;
best_prev    = pop(1,3); % simpan fitness terbaik saat ini sebagai pembanding di generasi berikutnya

for g = 1:N
    popc = crossover(pop, n, max_beta, max_gamma);
    popc = fitnessEval(popc, n, S, I, R, dt); % seberapa bagus tiap child hasil crossover
    popm = mutation(popc, n, g); % buat variasi baru (nambahin perubahan kecil acak ke tiap child)
    popm = fitnessEval(popm, n, S, I, R, dt); % seberapa bagus setiap individu hasil mutasi

    popAll = [pop; popc; popm]; % gabungin semua individu
    popAll = sortrows(popAll, 3);
    popAll = unique(popAll, 'rows'); % hapus individu yang kembar persis biar ga duplikat
    popAll = sortrows(popAll, 3);

    pop = popAll(1:n, :); % ambil individu terbaik sebagai populasi generasi berikutnya

    fprintf('Generasi %d: fitness terbaik = %.6f | beta=%.6f | gamma=%.6f\n', ...
        g, pop(1,3), pop(1,1), pop(1,2))

    if abs(pop(1,3) - best_prev) < 1e-6
        stagnasi = stagnasi + 1;
    else
        stagnasi = 0;
    end
    best_prev = pop(1,3);

    if stagnasi >= max_stagnasi
        fprintf('\nKonvergen di generasi %d, early stopping.\n', g)
        break
    end
end

%% Hasil terbaik
best = pop(1,:);
fprintf('\nbeta estimasi  = %.5f\n', best(1))
fprintf('beta true      = %.5f\n\n', 0.4)
fprintf('gamma estimasi = %.5f\n', best(2))
fprintf('gamma true     = %.5f\n', 0.04)

%% Fungsi bantu
function pop = createPopulation(n, max_beta, max_gamma)
    pop      = rand(n, 2);
    pop(:,1) = pop(:,1) * max_beta;
    pop(:,2) = pop(:,2) * max_gamma;
    pop(:,3) = zeros(n, 1);
end

function pop = fitnessEval(pop, n, S, I, R, dt)
    len = length(S);
    S0 = S(1); I0 = I(1); R0 = R(1);
    for k = 1:n
        bg       = pop(k,1:2);
        F        = Function10(bg, S, I, R);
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
            low = min(pop(a,j), pop(b,j));
            high = max(pop(a,j), pop(b,j));
            r  = high - low;
            popc(i,j) = low - alpha*r + rand*(r*(1+2*alpha));
        end
        % Clipping (membuat  nilai agar tetap dalam range yang ditentukan)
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

toc