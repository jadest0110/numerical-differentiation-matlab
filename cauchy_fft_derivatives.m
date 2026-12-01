function derivs = cauchy_fft_derivatives(f, z0, r, N, nmax)
%CAUCHY_FFT_DERIVATIVES Compute derivatives using Cauchy's integral formula and FFT.
%
% This function returns f^(0)(z0), f^(1)(z0), ..., f^(nmax)(z0)
% for an analytic function f.
%
% Circle samples:
%       z_k = z0 + r * exp(2*pi*i*k/N),  k = 0,...,N-1.
%
% MATLAB's fft convention is:
%       fft(fvals)(n+1) = sum_{k=0}^{N-1} f_k * exp(-2*pi*i*k*n/N).
%
% Therefore the normalised Fourier coefficient is:
%       F_n = fft(fvals)(n+1) / N.
%
% Cauchy's formula gives:
%       f^(n)(z0) approx factorial(n) / r^n * F_n.
%
% Inputs:
%   f     - analytic function handle
%   z0    - centre point
%   r     - positive contour radius
%   N     - number of contour points
%   nmax  - maximum derivative order
%
% Output:
%   derivs - column vector, derivs(n+1) approximates f^(n)(z0)

%% Error handling

if nargin ~= 5
    error('cauchy_fft_derivatives requires five inputs: f, z0, r, N, nmax.');
end
if ~isa(f, 'function_handle')
    error('Input f must be a function handle.');
end
if ~(isscalar(r) && isreal(r) && r > 0)
    error('Radius r must be a positive real scalar.');
end
if ~(isscalar(N) && isreal(N) && N == round(N) && N > 0)
    error('N must be a positive integer.');
end
if ~(isscalar(nmax) && isreal(nmax) && nmax == round(nmax) && nmax >= 0)
    error('nmax must be a non-negative integer.');
end
if nmax >= N
    error('nmax must be smaller than N.');
end

%% Contour samples

k = (0:N-1).';
theta = 2*pi*k/N;
z = z0 + r*exp(1i*theta);

fvals = f(z);

if any(~isfinite(real(fvals))) || any(~isfinite(imag(fvals)))
    error('Function values on the contour contain NaN or Inf.');
end

%% FFT-Cauchy derivative formula

F = fft(fvals) / N;       % normalised DFT coefficients

orders = (0:nmax).';
derivs = factorial(orders) .* F(orders + 1) ./ (r .^ orders);

end
