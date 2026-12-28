function r = p1(mpc)
define_constants

base = mpc.baseMVA;
nb = size(mpc.bus, 1);
[Ybus, Yf, Yt] = makeYbus(base, mpc.bus, mpc.branch);

active = mpc.gen(:, GEN_STATUS) > 0;
Pg = accumarray(mpc.gen(active, GEN_BUS), mpc.gen(active, PG), [nb, 1]);
Qg = accumarray(mpc.gen(active, GEN_BUS), mpc.gen(active, QG), [nb, 1]);
S = (Pg - mpc.bus(:, PD) + 1j * (Qg - mpc.bus(:, QD))) / base;

slack = find(mpc.bus(:, BUS_TYPE) == REF);
other = (1:nb)';
other(slack) = [];

V = complex(ones(nb, 1));
V(slack) = mpc.bus(slack, VM) * exp(1j * deg2rad(mpc.bus(slack, VA)));
Ydiag = full(diag(Ybus));
tol = 1e-4;
maxIter = 10000;

for k = 1:maxIter
    oldV = V;
    I = Ybus * oldV;
    V(other) = (conj(S(other) ./ oldV(other)) - I(other) ...
        + Ydiag(other) .* oldV(other)) ./ Ydiag(other);
    change = max(abs(V - oldV));
    if change < tol
        break
    end
end

if change >= tol
    error('Problem 1 Jacobi did not converge.');
end

from = mpc.branch(:, F_BUS);
to = mpc.branch(:, T_BUS);
If = Yf * V;
It = Yt * V;
Sf = base * V(from) .* conj(If);
St = base * V(to) .* conj(It);
Ibus = Ybus * V;
Sslack = base * V(slack) .* conj(Ibus(slack)) ...
    + mpc.bus(slack, PD) + 1j * mpc.bus(slack, QD);

r.V = V;
r.iterations = k;
r.change = change;
r.slackP = real(Sslack);
r.slackQ = imag(Sslack);
r.busTable = table(mpc.bus(:, BUS_I), abs(V), rad2deg(angle(V)), ...
    'VariableNames', {'Bus', 'Voltage_pu', 'Angle_deg'});
r.branchTable = table(from, to, real(Sf), imag(Sf), real(St), imag(St), ...
    abs(If), rad2deg(angle(If)), abs(It), rad2deg(angle(It)), ...
    'VariableNames', {'From', 'To', 'Pf_MW', 'Qf_MVAr', 'Pt_MW', ...
    'Qt_MVAr', 'If_pu', 'If_deg', 'It_pu', 'It_deg'});
end
