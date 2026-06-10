function F = problem_time(t, u, beta, gamma, N)

    S = u(1);
    I = u(2);
    % R = u(3); % tidak digunakan langsung

    dS = -beta * S * I / N;
    dI =  beta * S * I / N - gamma * I;
    dR =  gamma * I;

    F = [dS dI dR];
end