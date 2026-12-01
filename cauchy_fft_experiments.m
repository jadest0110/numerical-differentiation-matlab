function results = cauchy_fft_experiments()
%CAUCHY_FFT_EXPERIMENTS Cauchy-FFT experiments: High-order derivatives via FFT.
%
% Evaluates the Cauchy-FFT solver and its numerical sensitivity.
%
% Test function:
%       f(z) = exp(z)/(sin(z)^3 + cos(z)^3).
%
% Exact value:
%       f^(5)(0) = -164.
%
% It performs:
%   (a) FFT-Cauchy implementation with z0 = 0, r = 0.4, N = 32.
%   (b) Computation of f^(5)(0).
%   Accuracy study for N = 16, 32, 64, 128.
%   Radius comparison using r = 0.3 and r = 0.4 for all N values,
%       giving 2 x 4 = 8 reported results.
%   (e) Validation on f(z) = exp(z), where all derivatives at 0 equal 1.

%% Problem setup

f_analytic = @(z) exp(z) ./ (sin(z).^3 + cos(z).^3);

z0 = 0;
r_primary = 0.4;
N_primary = 32;
nmax = 5;
exact_fifth = -164;

fprintf('\n-------------------- Cauchy-FFT experiments --------------------\n');
fprintf('High-order derivatives via FFT and Cauchy integral formula\n');
fprintf('Test function: f(z) = exp(z)/(sin(z)^3 + cos(z)^3)\n');
fprintf('Exact value:   f^(5)(0) = %.0f\n\n', exact_fifth);

%% Primary computation

derivs_primary = cauchy_fft_derivatives(f_analytic, z0, r_primary, N_primary, nmax);
fifth_primary = derivs_primary(6);
err_primary = abs(real(fifth_primary) - exact_fifth);

fprintf('Primary FFT-Cauchy computation\n');
fprintf('        Centre z0 = %.1f, radius r = %.1f, number of points N = %d\n', ...
    z0, r_primary, N_primary);
fprintf('        Approximate f^(5)(0) = %.15f%+.3ei\n', ...
    real(fifth_primary), imag(fifth_primary));
fprintf('        Absolute error       = %.4e\n\n', err_primary);

%% Accuracy dependence on N for the primary radius r = 0.4

N_values = [16, 32, 64, 128];

fifth_values = zeros(size(N_values));
errors_N = zeros(size(N_values));

for j = 1:length(N_values)
    N = N_values(j);
    derivs = cauchy_fft_derivatives(f_analytic, z0, r_primary, N, nmax);
    fifth_values(j) = derivs(6);
    errors_N(j) = abs(real(derivs(6)) - exact_fifth);
end

convergence_table = table(N_values(:), real(fifth_values(:)), imag(fifth_values(:)), errors_N(:), ...
    'VariableNames', {'N', 'RealApproxFifth', 'ImagApproxFifth', 'AbsoluteError'});

fprintf('\nAccuracy dependence on N, with fixed r = 0.4:\n');
disp(convergence_table);

%% Radius effect across all N values

% Both radii lie within the stated analytic region |z| < 0.5.
% Hence both r = 0.3 and r = 0.4 are valid choices inside the analytic region.
r_values = [0.3, 0.4];

num_rows = length(r_values) * length(N_values);
radius_col = zeros(num_rows, 1);
N_col = zeros(num_rows, 1);
fifth_radius_values = zeros(num_rows, 1);
errors_radius = zeros(num_rows, 1);

row = 0;
for ir = 1:length(r_values)
    r = r_values(ir);
    for j = 1:length(N_values)
        N = N_values(j);
        row = row + 1;

        derivs = cauchy_fft_derivatives(f_analytic, z0, r, N, nmax);
        approx = derivs(6);

        radius_col(row) = r;
        N_col(row) = N;
        fifth_radius_values(row) = approx;
        errors_radius(row) = abs(real(approx) - exact_fifth);
    end
end

radius_table = table(radius_col, N_col, real(fifth_radius_values), ...
    imag(fifth_radius_values), errors_radius, ...
    'VariableNames', {'Radius', 'N', 'RealApproxFifth', 'ImagApproxFifth', 'AbsoluteError'});

fprintf('\nRadius comparison across all N values:\n');
disp(radius_table);

%% Validation test: f(z) = exp(z)

f_exp = @(z) exp(z);
nmax_test = 5;

derivs_exp = cauchy_fft_derivatives(f_exp, 0, r_primary, N_primary, nmax_test);

orders_test = (0:nmax_test).';
exact_exp = ones(nmax_test + 1, 1);
errors_exp = abs(real(derivs_exp) - exact_exp);

exp_test_table = table(orders_test, real(derivs_exp), imag(derivs_exp), errors_exp, ...
    'VariableNames', {'DerivativeOrder', 'RealApprox', 'ImagApprox', 'AbsoluteError'});

fprintf('Validation test using f(z) = exp(z): all derivatives at 0 should equal 1.\n');
disp(exp_test_table);

%% Figures

figure('Color', 'w', 'Name', 'Cauchy-FFT experiments: Accuracy vs N');
semilogy(N_values, max(errors_N, eps), 'b-o', 'LineWidth', 1.5);
xlabel('Number of contour points N');
ylabel('Absolute error in f^{(5)}(0)');
title('Cauchy-FFT experiments: Accuracy dependence on N, r = 0.4');
grid on;
set(gca, 'FontSize', 12);

figure('Color', 'w', 'Name', 'Cauchy-FFT experiments: Radius effect across N');
hold on;
set(gca, 'YScale', 'log');
for ir = 1:length(r_values)
    r = r_values(ir);
    idx = radius_col == r;
    semilogy(N_col(idx), max(errors_radius(idx), eps), '-o', 'LineWidth', 1.5);
end
xlabel('Number of contour points N');
ylabel('Absolute error in f^{(5)}(0)');
title('Cauchy-FFT experiments: Radius comparison across N');
legend('r = 0.3', 'r = 0.4', 'Location', 'southwest');
grid on;
set(gca, 'FontSize', 12);

%% Store results for main.m

results = struct();

results.f_analytic = f_analytic;
results.z0 = z0;
results.r_primary = r_primary;
results.N_primary = N_primary;
results.nmax = nmax;
results.exact_fifth = exact_fifth;

results.derivs_primary = derivs_primary;
results.fifth_primary = fifth_primary;
results.err_primary = err_primary;

results.N_values = N_values;
results.fifth_values = fifth_values;
results.errors_N = errors_N;
results.convergence_table = convergence_table;

results.r_values = r_values;
results.radius_col = radius_col;
results.N_col = N_col;
results.fifth_radius_values = fifth_radius_values;
results.errors_radius = errors_radius;
results.radius_table = radius_table;

results.exp_test_table = exp_test_table;

end
