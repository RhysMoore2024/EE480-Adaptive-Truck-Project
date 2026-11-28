function print_table(title_str, masses, C, data, fmt)
% print_table.m - prints one results table, rows = masses, columns = controllers
fprintf('\n%s\n', title_str);
fprintf('%6s', 'Mass');
for ci = 1:numel(C), fprintf('%18s', C{ci}{1}); end
fprintf('\n');
for mi = 1:numel(masses)
    fprintf('%6d', masses(mi));
    for ci = 1:numel(C), fprintf(['%18s'], sprintf(fmt, data(mi,ci))); end
    fprintf('\n');
end
end
