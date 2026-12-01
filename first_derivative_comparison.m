function results = first_derivative_comparison()
%FIRST_DERIVATIVE_COMPARISON Error trade-off simulation for first derivatives.
%
% Compares first-derivative approximations over a range of step sizes.
% It compares:
%   1. Forward finite difference
%   2. Complex-step derivative approximation
%
% Test problem:
%   f(x) = sin(x), x0 = pi/4,
%   exact derivative f'(x0) = cos(pi/4).
%
% The computation uses 100 logarithmically spaced step sizes
% h in [10^(-16), 10^(-1)].
%
% Output:
%   results - structure containing approximations, errors and best h values

%% Define test function and exact derivative

f_sin = @(x) sin(x);

x0 = pi/4;
exact = cos(x0);

if ~isfinite(exact)
    error('First-derivative comparison: exact derivative is not finite.');
end

%% Generate logarithmically spaced step sizes

h_vals = logspace(-16, -1, 100);

if any(h_vals <= 0)
    error('First-derivative comparison: all step sizes must be positive.');
end

%% Vectorised derivative approximations

% Forward finite difference:
% f'(x) approx [f(x+h)-f(x)]/h
fd_approx = (f_sin(x0 + h_vals) - f_sin(x0)) ./ h_vals;

% Complex-step approximation:
% f'(x) approx Im{f(x+ih)}/h
cs_approx = imag(f_sin(x0 + 1i*h_vals)) ./ h_vals;

%% Absolute errors

err_fd = abs(fd_approx - exact);
err_cs = abs(cs_approx - exact);

if any(~isfinite(err_fd)) || any(~isfinite(err_cs))
    error('First-derivative comparison: non-finite errors detected.');
end

%% Identify empirical optimal step sizes and minimum errors

[fd_min_err, idx_fd] = min(err_fd);
[cs_min_err, idx_cs] = min(err_cs);

hopt_fd = h_vals(idx_fd);
hbest_cs = h_vals(idx_cs);

%% Print numerical results

fprintf('-------------------- First-derivative comparison --------------------\n');
fprintf('Error trade-off simulation for f(x) = sin(x)\n');
fprintf('x0 = pi/4\n');
fprintf('Exact derivative cos(pi/4) = %.16f\n\n', exact);

fprintf('Forward finite difference:\n');
fprintf('  Empirical optimal h      = %.4e\n', hopt_fd);
fprintf('  Minimum absolute error   = %.4e\n\n', fd_min_err);

fprintf('Complex-step approximation:\n');
fprintf('  Empirical best h         = %.4e\n', hbest_cs);
fprintf('  Minimum absolute error   = %.4e\n\n', cs_min_err);

%% Display a small numerical table in the Command Window

first_table = table(h_vals(:), fd_approx(:), cs_approx(:), err_fd(:), err_cs(:), ...
    'VariableNames', {'h', 'ForwardFD', 'ComplexStep', 'ErrorForwardFD', 'ErrorComplexStep'});

fprintf('First-derivative comparison table preview: first 5 rows\n');
disp(first_table(1:5, :));
fprintf('First-derivative comparison table preview: last 5 rows\n');
disp(first_table(end-4:end, :));

%% Prepare errors for log-log plotting

% loglog cannot show zeros. eps is used as the lower plotting floor because
% it represents machine precision for double precision arithmetic.
plot_err_fd = max(err_fd, eps);
plot_err_cs = max(err_cs, eps);

%% Log-log plot

figure('Color', 'w', 'Name', 'First-derivative comparison: Error trade-off');

marker_idx = 1:10:length(h_vals);

loglog(h_vals, plot_err_fd, 'b-o', ...
    'LineWidth', 1.5, ...
    'MarkerIndices', marker_idx);
hold on;

loglog(h_vals, plot_err_cs, 'r-s', ...
    'LineWidth', 1.5, ...
    'MarkerIndices', marker_idx);

xlabel('Step size h');
ylabel('Absolute error');
title('First-derivative comparison: Error comparison for f(x)=sin(x) at x=\pi/4');
legend('Forward finite difference', 'Complex-step', 'Location', 'southwest');
grid on;
set(gca, 'FontSize', 12);
ylim([1e-16, 1e0]);

%% Store results

results = struct();

results.x0 = x0;
results.exact = exact;
results.h_vals = h_vals;

results.fd_approx = fd_approx;
results.cs_approx = cs_approx;

results.err_fd = err_fd;
results.err_cs = err_cs;

results.hopt_fd = hopt_fd;
results.fd_min_err = fd_min_err;

results.hbest_cs = hbest_cs;
results.cs_min_err = cs_min_err;

results.table = first_table;

end
