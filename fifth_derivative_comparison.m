function results = fifth_derivative_comparison(fft_results)
%FIFTH_DERIVATIVE_COMPARISON Demonstrate high-order finite difference failure.
%
% Compares real-axis finite differences with contour-based differentiation.
%
% It uses the same analytic function as Cauchy-FFT experiments, restricted to the real axis:
%
%       g(x) = exp(x) / (sin(x)^3 + cos(x)^3).
%
% The exact value is:
%
%       g^(5)(0) = -164.
%
% The code evaluates the Central finite difference for the fifth derivative stencil over
% logarithmically spaced step sizes and compares its best error with the
% FFT-Cauchy method from Cauchy-FFT experiments.
%
% Input:
%   fft_results - optional structure returned by cauchy_fft_experiments
%
% Output:
%   results       - structure containing finite difference errors

%% Define real-axis function and exact value

f_analytic = @(z) exp(z) ./ (sin(z).^3 + cos(z).^3);
g_real = @(x) real(f_analytic(x + 0i));

x0 = 0;
exact_fifth = -164;

%% Step sizes

h_vals = logspace(-12, -1, 100);

if any(h_vals <= 0)
    error('Fifth-derivative comparison: all step sizes must be positive.');
end

%% Vectorised Central finite difference for the fifth derivative

fd5_approx = fifth_derivative_fd5(g_real, x0, h_vals);
err_fd5 = abs(fd5_approx - exact_fifth);

if any(~isfinite(err_fd5))
    error('Fifth-derivative comparison: non-finite finite-difference errors detected.');
end

%% Empirical best step and minimum error

[fd5_min_err, idx_fd5] = min(err_fd5);
hbest_fd5 = h_vals(idx_fd5);
fd5_best_value = fd5_approx(idx_fd5);

%% FFT-Cauchy comparison value

if nargin >= 1 && isstruct(fft_results) && isfield(fft_results, 'fifth_primary')
    fft_reference_value = fft_results.fifth_primary;
    fft_reference_error = abs(real(fft_reference_value) - exact_fifth);
else
    derivs_fft = cauchy_fft_derivatives(f_analytic, 0, 0.4, 32, 5);
    fft_reference_value = derivs_fft(6);
    fft_reference_error = abs(real(fft_reference_value) - exact_fifth);
end

%% Print numerical results

fprintf('\n-------------------- Fifth-derivative comparison --------------------\n');
fprintf('High-order finite difference failure\n');
fprintf('Exact f^(5)(0) = %.0f\n\n', exact_fifth);

fprintf('Central finite difference for the fifth derivative:\n');
fprintf('  Empirical best h          = %.4e\n', hbest_fd5);
fprintf('  Best approximation        = %.12f\n', fd5_best_value);
fprintf('  Minimum absolute error    = %.4e\n\n', fd5_min_err);

fprintf('FFT-Cauchy comparison:\n');
fprintf('  Approximation             = %.12f%+.3ei\n', real(fft_reference_value), imag(fft_reference_value));
fprintf('  Absolute error            = %.4e\n\n', fft_reference_error);

%% Display tables in the Command Window

fifth_table = table(h_vals(:), fd5_approx(:), err_fd5(:), ...
    'VariableNames', {'h', 'FD5Approximation', 'AbsoluteError'});

fprintf('Fifth-derivative comparison table preview: first 5 rows\n');
disp(fifth_table(1:5, :));
fprintf('Fifth-derivative comparison table preview: last 5 rows\n');
disp(fifth_table(end-4:end, :));

comparison_table = table( ...
    ["Central finite difference for the fifth derivative"; "FFT-Cauchy method"], ...
    [fd5_best_value; real(fft_reference_value)], ...
    [0; imag(fft_reference_value)], ...
    [fd5_min_err; fft_reference_error], ...
    'VariableNames', {'Method', 'RealApproximation', 'ImagApproximation', 'AbsoluteError'});

fprintf('Fifth-derivative comparison method comparison table\n');
disp(comparison_table);

%% Plot finite difference failure

figure('Color', 'w', 'Name', 'Fifth-derivative comparison: High-order finite difference failure');

loglog(h_vals, max(err_fd5, eps), 'k-', 'LineWidth', 1.5);
hold on;

% Mark empirical best point
loglog(hbest_fd5, max(fd5_min_err, eps), 'ro', 'MarkerSize', 7, 'LineWidth', 1.5);

% Show FFT-Cauchy reference error as a horizontal line
yline(max(fft_reference_error, eps), 'b--', 'LineWidth', 1.5);

xlabel('Step size h');
ylabel('Absolute error in f^{(5)}(0)');
title('Fifth-derivative comparison: Central finite difference for the fifth derivative error');
legend('Fifth-derivative central FD', 'Empirical best FD point', 'FFT-Cauchy error', ...
    'Location', 'southwest');
grid on;
set(gca, 'FontSize', 12);

%% Store results

results = struct();

results.x0 = x0;
results.exact_fifth = exact_fifth;
results.h_vals = h_vals;

results.fd5_approx = fd5_approx;
results.err_fd5 = err_fd5;

results.hbest_fd5 = hbest_fd5;
results.fd5_best_value = fd5_best_value;
results.fd5_min_err = fd5_min_err;

results.fft_reference_value = fft_reference_value;
results.fft_reference_error = fft_reference_error;

results.fifth_table = fifth_table;
results.comparison_table = comparison_table;

end
