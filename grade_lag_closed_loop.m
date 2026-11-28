% grade_lag_closed_loop.m - extended version of rls_closed_loop.m
% Engine lag 0.5 s throughout. Payload added at 15 s (1000 -> 2000 kg),
% reference dither for 10 s after the swap (as in Section 4.3), then a 3 %
% hill from 40 s to 60 s. Compares the original estimator with the new one.
% Needs sim_truck.m in the same folder.
clear; clc;

T = 0.1;  N = 800;  t = (0:N-1)'*T;
k_swap = 150;  k_up = 400;  k_down = 600;
r = 5;

m_true = 1000*ones(N,1);  m_true(k_swap:end) = 2000;
grade  = zeros(N,1);      grade(k_up+1:k_down) = 0.03;

r_eff = r*ones(N,1);
for k = 1:N
    if k > k_swap && k < k_swap + 100
        r_eff(k) = r + 0.5*sign(sin(2*pi*0.5*k*T));   % +-0.5 m/s square wave
    end
end

p = struct('T',T,'N',N,'b',50,'tau_e',0.5,'m',m_true,'grade',grade, ...
    'r',r_eff,'ctrl','adaptive','Kp0',300,'Ki0',15, ...
    'lambda',0.95,'gain_every',10);

p.est = 'level';        p.use_ff = false;   o1 = sim_truck(p);
p.est = 'incremental';  p.use_ff = true;    o2 = sim_truck(p);

% ---- numbers for the report ----
for c = 1:2
    if c == 1, o = o1; name = 'Original estimator'; else, o = o2; name = 'New estimator + gradient feedforward'; end
    fprintf('\n%s\n', name);
    fprintf('  m_hat at 39 s = %.0f kg (true 2000), at 59 s = %.0f kg, at 79 s = %.0f kg\n', ...
        o.m_hat(390), o.m_hat(590), o.m_hat(end));
    fprintf('  b_hat at 39 s = %.1f, at 59 s = %.1f, at 79 s = %.1f Ns/m (true 50)\n', ...
        o.b_hat(390), o.b_hat(590), o.b_hat(end));
    fprintf('  gradient estimate at 59 s = %.2f %% (true 3 %%)\n', 100*o.s_hat(590));
    seg = o.v(k_up+1:k_down);
    fprintf('  speed drop on the hill = %.2f m/s\n', r - min(seg));
    seg = o.v(k_down+1:end);
    fprintf('  overshoot leaving the hill = %.2f m/s\n', max(seg) - r);
    fprintf('  peak acceleration over the run = %.2f m/s^2\n', max(abs(diff([0; o.v])))/T);
end

% ---- plots ----
fig = figure('Position', [100 100 800 800]);   % saved as closed_loop_lag_grade.png
subplot(3,1,1); hold on; grid on;
plot(t, r_eff, 'k--', t, o1.v, t, o2.v);
ylabel('v (m/s)'); legend('reference','original','new','Location','southeast');
title('Mass change at 15 s, 3 % hill from 40 s to 60 s, engine lag 0.5 s');
subplot(3,1,2); hold on; grid on;
plot(t, m_true, 'k--', t, o1.m_hat, t, o2.m_hat);
ylabel('mass (kg)'); ylim([0 6000]);
legend('true','original','new','Location','northwest');
subplot(3,1,3); hold on; grid on;
plot(t, 100*grade, 'k--', t, 100*o2.s_hat);
xlabel('t (s)'); ylabel('gradient (%)'); legend('true','estimated','Location','northwest');
print(fig, 'closed_loop_lag_grade.png', '-dpng', '-r150');
