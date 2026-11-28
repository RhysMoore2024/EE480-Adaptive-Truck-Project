% controller_sweep_ext.m - fixed vs adaptive PI on the extended model
% (engine lag + road gradient). Needs sim_truck.m in the same folder.
%
% Test 1: 0 -> 5 m/s step on a flat road, with engine lag  (same specs as Table 5.1)
% Test 2: truck holding 5 m/s meets a 3 % uphill gradient at t = 60 s
% Test 3: sensitivity of the adaptive controller to the engine lag value
clear; clc;

T      = 0.1;
b0     = 50;
tau_e  = 0.5;              % engine/driveline lag (s)
grade  = 0.03;             % 3 % gradient, sin(theta) ~ 0.03
masses = [1000 2000 4000 8000];
r      = 5;

% {name, ctrl, Kp0, Ki0, estimator, feedforward, set-point weight}
% Fixed G: tuned at 2000 kg for hills, both poles at s = -0.5, I-P form
C = { {'Fixed E',          'fixed',     300,  15, 'level',       false, 1}, ...
      {'Fixed L',          'fixed',     600,  15, 'level',       false, 1}, ...
      {'Fixed G',          'fixed',    1950, 500, 'level',       false, 0}, ...
      {'Adaptive (orig.)', 'adaptive',  300,  15, 'level',       false, 1}, ...
      {'Adaptive (new)',   'adaptive',  300,  15, 'incremental', true,  1} };
nc = numel(C);

base = struct('T',T,'b',b0,'tau_e',tau_e,'lambda',0.95,'gain_every',10);

%% ---------------- Test 1: step response with engine lag ----------------
N = 600;
res1 = struct();
for mi = 1:numel(masses)
    for ci = 1:nc
        p = base;  p.N = N;
        p.m = masses(mi)*ones(N,1);  p.grade = zeros(N,1);  p.r = r*ones(N,1);
        [~, p.ctrl, p.Kp0, p.Ki0, p.est, p.use_ff, p.sp_weight] = C{ci}{:};
        o = sim_truck(p);
        [res1.settle(mi,ci), res1.rise(mi,ci), res1.os(mi,ci), res1.apeak(mi,ci)] = ...
            step_metrics(o.v, o.t, r, T);
    end
end

fprintf('TEST 1: 0 -> 5 m/s step, engine lag %.1f s, flat road\n', tau_e);
print_table('Settling time (s), spec <= 15', masses, C, res1.settle, '%9.1f');
print_table('Rise time (s), spec <= 10',     masses, C, res1.rise,   '%9.1f');
print_table('Overshoot (%), spec <= 2',      masses, C, res1.os,     '%9.2f');
print_table('Peak accel (m/s^2), spec <= 1.5', masses, C, res1.apeak, '%9.2f');

%% ---------------- Test 2: 3 % hill at t = 60 s ----------------
N = 1800;  k_hill = 600;
res2 = struct();
for mi = 1:numel(masses)
    for ci = 1:nc
        p = base;  p.N = N;
        p.m = masses(mi)*ones(N,1);  p.r = r*ones(N,1);
        p.grade = zeros(N,1);  p.grade(k_hill+1:end) = grade;
        [~, p.ctrl, p.Kp0, p.Ki0, p.est, p.use_ff, p.sp_weight] = C{ci}{:};
        o = sim_truck(p);

        seg = o.v(k_hill+1:end);
        res2.dip(mi,ci) = r - min(seg);
        last_out = find(abs(seg - r) > 0.02*r, 1, 'last');
        if isempty(last_out),          res2.rec(mi,ci) = 0;
        elseif last_out >= numel(seg), res2.rec(mi,ci) = NaN;
        else,                          res2.rec(mi,ci) = last_out*T;
        end
        res2.mhat(mi,ci) = o.m_hat(end);
        res2.bhat(mi,ci) = o.b_hat(end);
        res2.shat(mi,ci) = 100*o.s_hat(end);
        if mi == numel(masses), hill_runs{ci} = o; end %#ok<SAGROW>
    end
end

fprintf('\nTEST 2: 3 %% uphill gradient at t = 60 s while holding 5 m/s\n');
print_table('Speed drop (m/s)',                         masses, C, res2.dip,  '%9.2f');
print_table('Time back inside 2 % band (s), NaN = never in 120 s', masses, C, res2.rec, '%9.1f');
print_table('Mass estimate at end (kg)',                masses, C(4:5), res2.mhat(:,4:5), '%9.0f');
print_table('Resistance estimate at end (Ns/m)',        masses, C(4:5), res2.bhat(:,4:5), '%9.1f');
print_table('Gradient estimate at end (%)',             masses, C(5),   res2.shat(:,5),   '%9.2f');

%% ---------------- Test 3: engine lag sensitivity (adaptive, new) ----------------
lags = [0 0.25 0.5 0.83 1.0 1.5];
N = 600;
fprintf('\nTEST 3: adaptive (new) at 8000 kg, 0 -> 5 m/s step, varying engine lag\n');
fprintf('tau_e (s)  zeta    settle   rise    OS(%%)   a_peak\n');
for li = 1:numel(lags)
    p = base;  p.N = N;  p.tau_e = lags(li);
    p.m = 8000*ones(N,1);  p.grade = zeros(N,1);  p.r = r*ones(N,1);
    [~, p.ctrl, p.Kp0, p.Ki0, p.est, p.use_ff, p.sp_weight] = C{5}{:};
    o = sim_truck(p);
    [s, ri, os, ap] = step_metrics(o.v, o.t, r, T);
    if lags(li) > 0, z = 1/(2*sqrt(0.3*lags(li))); else, z = Inf; end
    fprintf('%6.2f   %6.2f   %6.1f   %5.1f   %6.2f   %6.2f\n', lags(li), z, s, ri, os, ap);
end

save('sweep_ext_results.mat', 'res1', 'res2', 'masses', 'C', 'tau_e', 'grade');

%% ---------------- plot: hill response at 8000 kg ----------------
t = hill_runs{1}.t;
fig = figure('Position', [100 100 800 600]);   % saved as hill_8000kg.png
subplot(2,1,1); hold on; grid on;
for ci = 1:nc, plot(t, hill_runs{ci}.v); end
plot([60 60], [2 6], 'k:');
xlabel('t (s)'); ylabel('v (m/s)'); ylim([2 6]);
legend(cellfun(@(c) c{1}, C, 'UniformOutput', false), 'Location', 'southeast');
title('8000 kg truck meets a 3 % gradient at t = 60 s (engine lag 0.5 s)');
subplot(2,1,2); hold on; grid on;
plot(t, hill_runs{4}.m_hat, t, hill_runs{5}.m_hat);
plot([t(1) t(end)], [8000 8000], 'k--');
xlabel('t (s)'); ylabel('mass estimate (kg)');
legend('original RLS', 'incremental RLS', 'true', 'Location', 'northwest');
print(fig, 'hill_8000kg.png', '-dpng', '-r150');
