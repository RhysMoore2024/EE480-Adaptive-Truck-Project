function out = sim_truck(p)
% sim_truck.m - one closed-loop run of the extended truck model
%
% Plant (continuous time, simulated exactly between samples):
%   m*dv/dt     = F - b*v - m*g*sin(theta)   road gradient as a load force
%   tau_e*dF/dt = u - F                      first-order engine/driveline lag
%
% Controller:  u = Kp*(w*r - v) + Ki*integral(r - v) + u_ff
%
% Fields of p:
%   T, N, b, tau_e        sample time, samples, resistance, engine lag (0 = no lag)
%   m(N), grade(N), r(N)  true mass, sin(theta) and reference speed, per sample
%   ctrl                  'fixed' or 'adaptive'
%   Kp0, Ki0              initial (or fixed) gains
%   est                   'level'       original RLS on v[k+1] = a v[k] + beta F[k]
%                         'incremental' RLS on the differences of that model,
%                                       which removes any constant load force,
%                                       plus a separate gradient estimate. RLS
%                                       only updates while the force is changing
%   use_ff                true = add gradient feedforward u_ff = m_hat*g*s_hat
%   lambda                forgetting factor
%   gain_every            gain update interval in samples
%   sp_weight             (optional) set-point weight w on the P term, default 1.
%                         0 gives an I-P controller: u = Ki*int(r - v) - Kp*v,
%                         same hill rejection but no overshoot from the PI zero

g  = 9.81;
T  = p.T;  N = p.N;  b = p.b;  te = p.tau_e;
if te > 0, ae = exp(-T/te); else, ae = 0; end
if isfield(p, 'sp_weight'), w = p.sp_weight; else, w = 1; end

% plant states
v = 0;  F = 0;  integ = 0;

% controller / estimator states
Kp = p.Kp0;  Ki = p.Ki0;
m_hat = 1000;  b_hat = 50;           % start from the empty truck
s_hat = 0;  u_ff = 0;
F_hat = 0;                           % wheel force rebuilt from u (known lag)
v_prev = 0;  Fe_prev = 0;
theta = [exp(-b*T/1000); (1 - exp(-b*T/1000))/b];
P     = 1000*eye(2);
gain_tick = 0;

out.v = zeros(N,1); out.u = zeros(N,1); out.F = zeros(N,1);
out.m_hat = zeros(N,1); out.b_hat = zeros(N,1); out.s_hat = zeros(N,1);
out.Kp = zeros(N,1); out.Ki = zeros(N,1); out.u_ff = zeros(N,1);

for k = 1:N
    m = p.m(k);  sth = p.grade(k);

    % ---- controller ----
    e     = p.r(k) - v;
    integ = integ + e*T;
    u     = Kp*(w*p.r(k) - v) + Ki*integ + u_ff;

    % ---- plant: exact zero-order-hold step over one sample ----
    if te > 0
        A  = [-b/m, 1/m; 0, -1/te];
        B  = [0, -g; 1/te, 0];                  % inputs [u; sin(theta)]
        M  = expm([A, B; zeros(2,4)]*T);
        x  = M(1:2,1:2)*[v; F] + M(1:2,3:4)*[u; sth];
        F_avg  = u + (F - u)*(te/T)*(1 - ae);   % mean wheel force over the sample
        v_next = x(1);  F_next = x(2);
    else
        a0 = exp(-b*T/m);
        v_next = a0*v + (1 - a0)/b*(u - m*g*sth);
        F_next = u;  F_avg = u;
    end

    % ---- wheel force seen by the estimator ----
    % The lag is a property of the powertrain, not the payload, so it is
    % treated as known: the mean force over the sample is rebuilt from u.
    if te > 0
        F_est = u + (F_hat - u)*(te/T)*(1 - ae);
        F_hat = ae*F_hat + (1 - ae)*u;
    else
        F_est = u;
    end

    % ---- estimator and gain update ----
    if strcmp(p.ctrl, 'adaptive')
        if strcmp(p.est, 'incremental')
            % dv[k+1] = a*dv[k] + beta*dF[k]   (constant load force drops out)
            phi = [v - v_prev; F_est - Fe_prev];
            y   = v_next - v;
            % only learn while the force is clearly changing; while cruising
            % on a changing hill the data says more about the hill than the mass
            do_update = abs(F_est - Fe_prev) > 0.005*m_hat;
        else
            phi = [v; F_est];
            y   = v_next;
            do_update = true;
        end
        if do_update
            K     = P*phi / (p.lambda + phi'*P*phi);
            theta = theta + K*(y - phi'*theta);
            P     = (P - K*phi'*P)/p.lambda;
            if trace(P) > 2000                     % stop covariance wind-up
                P = P*2000/trace(P);
            end
        end

        a_hat = theta(1);  beta_hat = theta(2);
        if beta_hat > 0 && a_hat > 0 && a_hat < 1
            b_new = (1 - a_hat)/beta_hat;
            m_new = -b_new*T/log(a_hat);
            b_hat = min(max(b_new, 10), 200);
            m_hat = min(max(m_new, 500), 20000);
        end

        if strcmp(p.est, 'incremental')
            % whatever the model cannot explain is the load force
            a_u    = exp(-b_hat*T/m_hat);
            beta_u = (1 - a_u)/b_hat;
            resid  = v_next - a_u*v - beta_u*F_est;      % = -beta*m*g*sin(theta)
            s_raw  = -resid/(beta_u*m_hat*g);
            s_hat  = 0.8*s_hat + 0.2*s_raw;              % ~0.5 s smoothing
            s_hat  = min(max(s_hat, -0.1), 0.1);         % +-10 % grade limit
        end

        gain_tick = gain_tick + 1;
        if gain_tick >= p.gain_every
            Kp = 0.3*m_hat;
            Ki = 0.3*b_hat;
            gain_tick = 0;
        end
        if p.use_ff
            u_ff = m_hat*g*s_hat;           % force needed to hold the hill
        end
    end

    out.v(k) = v_next;  out.u(k) = u;  out.F(k) = F_avg;
    out.m_hat(k) = m_hat;  out.b_hat(k) = b_hat;  out.s_hat(k) = s_hat;
    out.Kp(k) = Kp;  out.Ki(k) = Ki;  out.u_ff(k) = u_ff;

    v_prev = v;  Fe_prev = F_est;
    v = v_next;  F = F_next;
end
out.t = (0:N-1)'*T;
end
