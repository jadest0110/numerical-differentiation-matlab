%% Numerical Differentiation in MATLAB
% Entry point for the numerical differentiation experiments.
% Based on the author's undergraduate numerical analysis coursework.
% See README.md for attribution, results, and limitations.

clear; close all; clc;

%% Run First-derivative comparison

first_results = first_derivative_comparison();

%% Run Cauchy-FFT experiments

fft_results = cauchy_fft_experiments();

%% Run Fifth-derivative comparison

fifth_results = fifth_derivative_comparison(fft_results);

%% Final command-window summary

fprintf('\n==================== Final Summary ====================\n');

fprintf('\nFirst-derivative comparison:\n');
fprintf('  Forward FD empirical optimal h      = %.4e\n', first_results.hopt_fd);
fprintf('  Forward FD minimum absolute error   = %.4e\n', first_results.fd_min_err);
fprintf('  Complex-step empirical best h       = %.4e\n', first_results.hbest_cs);
fprintf('  Complex-step minimum absolute error = %.4e\n', first_results.cs_min_err);

fprintf('\nCauchy-FFT experiments:\n');
fprintf('  FFT-Cauchy f^(5)(0), N = %d, r = %.2f: %.12f\n', ...
    fft_results.N_primary, fft_results.r_primary, real(fft_results.fifth_primary));
fprintf('  FFT-Cauchy absolute error            = %.4e\n', fft_results.err_primary);

fprintf('\nFifth-derivative comparison:\n');
fprintf('  Fifth-derivative central FD empirical best h       = %.4e\n', fifth_results.hbest_fd5);
fprintf('  Fifth-derivative central FD minimum absolute error = %.4e\n', fifth_results.fd5_min_err);
fprintf('  FFT-Cauchy comparison error                 = %.4e\n', fifth_results.fft_reference_error);
