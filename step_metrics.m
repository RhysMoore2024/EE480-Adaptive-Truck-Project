function [settle, rise, OS, a_peak] = step_metrics(v, t, r, T)
% step_metrics.m - same definitions as controller_sweep.m
band = 0.02*r;
outside = find(abs(v - r) > band, 1, 'last');
if isempty(outside),       settle = 0;
elseif outside >= numel(v), settle = NaN;
else,                      settle = t(outside+1);
end
i10 = find(v >= 0.1*r, 1, 'first');
i90 = find(v >= 0.9*r, 1, 'first');
if isempty(i10) || isempty(i90), rise = NaN; else, rise = t(i90) - t(i10); end
OS = max(0, (max(v) - r)/r*100);
a_peak = max(abs(diff([0; v]))/T);
end
