function f = problem_time2(t, u, beta, gamma)

S = u(1);
I = u(2);
R = u(3);

N = S + I + R;

dS = -beta * S * I / N;
dI = beta * S * I / N - gamma * I;
dR = gamma * I;

f = [dS dI dR];
end