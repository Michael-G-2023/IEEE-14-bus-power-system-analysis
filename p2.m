function r = p2(mpc, compareRunpf)
if nargin < 2
    compareRunpf = true;
end

define_constants
base = mpc.baseMVA;
nb = size(mpc.bus, 1);
[Ybus, Yf, Yt] = makeYbus(base, mpc.bus, mpc.branch);

active = mpc.gen(:, GEN_STATUS) > 0;
Pg = accumarray(mpc.gen(active, GEN_BUS), mpc.gen(active, PG), [nb, 1]);
Qg = accumarray(mpc.gen(active, GEN_BUS), mpc.gen(active, QG), [nb, 1]);
S = (Pg - mpc.bus(:, PD) + 1j * (Qg - mpc.bus(:, QD))) / base;

slack = find(mpc.bus(:, BUS_TYPE) == REF);
pv = find(mpc.bus(:, BUS_TYPE) == PV);
other = (1:nb)';
other(slack) = [];

Vset = ones(nb, 1);
for g = find(active)'
    Vset(mpc.gen(g, GEN_BUS)) = mpc.gen(g, VG);
end
V = complex(ones(nb, 1));
V(slack) = Vset(slack) * exp(1j * deg2rad(mpc.bus(slack, VA)));
Ydiag = full(diag(Ybus));
tol = 1e-4;
maxIter = 10000;

for k = 1:maxIter
    oldV = V;
    I = Ybus * oldV;
    Siter = S;
    Qpv = imag(oldV .* conj(I));
    Siter(pv) = real(S(pv)) + 1j * Qpv(pv);
    V(other) = (conj(Siter(other) ./ oldV(other)) - I(other) ...
        + Ydiag(other) .* oldV(other)) ./ Ydiag(other);
    V(pv) = Vset(pv) .* exp(1j * angle(V(pv)));
    change = max(abs(V - oldV));
    if change < tol
        break
    end
end

if change >= tol
    error('Problem 2 Jacobi did not converge.');
end

from = mpc.branch(:, F_BUS);
to = mpc.branch(:, T_BUS);
If = Yf * V;
It = Yt * V;
Sf = base * V(from) .* conj(If);
St = base * V(to) .* conj(It);
loss = Sf + St;

rating = mpc.branch(:, RATE_A);
loading = NaN(size(rating));
rated = rating > 0;
loading(rated) = 100 * max(abs(Sf(rated)), abs(St(rated))) ./ rating(rated);

Ibus = Ybus * V;
Sbus = base * V .* conj(Ibus);
Sslack = Sbus(slack) + mpc.bus(slack, PD) + 1j * mpc.bus(slack, QD);
genBus = mpc.gen(active, GEN_BUS);
Pgen = mpc.gen(active, PG);
Pgen(genBus == slack) = real(Sslack);
Qgen = imag(Sbus(genBus)) + mpc.bus(genBus, QD);

r.V = V;
r.iterations = k;
r.change = change;
r.Sf = Sf;
r.St = St;
r.slackP = real(Sslack);
r.slackQ = imag(Sslack);
r.busTable = table(mpc.bus(:, BUS_I), abs(V), rad2deg(angle(V)), ...
    'VariableNames', {'Bus', 'Voltage_pu', 'Angle_deg'});
r.branchTable = table(from, to, real(Sf), imag(Sf), real(St), imag(St), ...
    real(loss), imag(loss), rating, loading, abs(If), rad2deg(angle(If)), ...
    abs(It), rad2deg(angle(It)), ...
    'VariableNames', {'From', 'To', 'Pf_MW', 'Qf_MVAr', 'Pt_MW', ...
    'Qt_MVAr', 'Ploss_MW', 'Qloss_MVAr', 'RateA_MVA', 'Loading_pct', ...
    'If_pu', 'If_deg', 'It_pu', 'It_deg'});
r.genTable = table(genBus, Pgen, Qgen, ...
    'VariableNames', {'Bus', 'Pgen_MW', 'Qgen_MVAr'});
r.congested = r.branchTable(loading >= 100, :);

if compareRunpf
    opts = mpoption('verbose', 0, 'out.all', 0, ...
        'pf.enforce_q_lims', 0, 'pf.tol', 1e-10);
    [pf, success] = runpf(mpc, opts);
    if ~success
        error('MATPOWER runpf did not converge.');
    end

    Vm = abs(V);
    Va = rad2deg(angle(V));
    r.compareBus = table(mpc.bus(:, BUS_I), Vm, pf.bus(:, VM), ...
        abs(Vm - pf.bus(:, VM)), Va, pf.bus(:, VA), abs(Va - pf.bus(:, VA)), ...
        'VariableNames', {'Bus', 'Jacobi_Vm', 'Runpf_Vm', 'Diff_Vm', ...
        'Jacobi_Angle_deg', 'Runpf_Angle_deg', 'Diff_Angle_deg'});
    r.compareBranch = table(from, to, real(Sf), pf.branch(:, PF), ...
        imag(Sf), pf.branch(:, QF), real(St), pf.branch(:, PT), ...
        imag(St), pf.branch(:, QT), ...
        'VariableNames', {'From', 'To', 'Jacobi_Pf_MW', 'Runpf_Pf_MW', ...
        'Jacobi_Qf_MVAr', 'Runpf_Qf_MVAr', 'Jacobi_Pt_MW', ...
        'Runpf_Pt_MW', 'Jacobi_Qt_MVAr', 'Runpf_Qt_MVAr'});
    r.compareGen = table(genBus, Pgen, pf.gen(active, PG), Qgen, ...
        pf.gen(active, QG), ...
        'VariableNames', {'Bus', 'Jacobi_Pgen_MW', 'Runpf_Pgen_MW', ...
        'Jacobi_Qgen_MVAr', 'Runpf_Qgen_MVAr'});
    branchDiff = [real(Sf) - pf.branch(:, PF); imag(Sf) - pf.branch(:, QF); ...
        real(St) - pf.branch(:, PT); imag(St) - pf.branch(:, QT)];
    r.maxVmDiff = max(r.compareBus.Diff_Vm);
    r.maxAngleDiff = max(r.compareBus.Diff_Angle_deg);
    r.maxBranchDiff = max(abs(branchDiff));
end
end
