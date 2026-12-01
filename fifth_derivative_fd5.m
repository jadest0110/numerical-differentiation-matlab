function fd5 = fifth_derivative_fd5(f, x0, h)
%FIFTH_DERIVATIVE_FD5 Central finite difference for the 5th derivative.
%
% This function implements the 5th-derivative central finite difference
% stencil (second-order truncation accuracy):
%
% f^(5)(x0) approx
% [-f(x0-3h) + 4f(x0-2h) - 5f(x0-h)
%  +5f(x0+h) - 4f(x0+2h) + f(x0+3h)] / (2h^5).
%
% Inputs:
%   f  - function handle, real-valued on the real axis
%   x0 - evaluation point
%   h  - positive step size or vector of positive step sizes
%
% Output:
%   fd5 - approximation to the 5th derivative for each h

%% Error handling

if nargin ~= 3
    error('fifth_derivative_fd5 requires three inputs: f, x0, h.');
end

if ~isa(f, 'function_handle')
    error('Input f must be a function handle.');
end

if any(h <= 0)
    error('All step sizes h must be positive.');
end

%% Vectorised finite difference stencil

fd5 = (-f(x0 - 3*h) + 4*f(x0 - 2*h) - 5*f(x0 - h) ...
       + 5*f(x0 + h) - 4*f(x0 + 2*h) + f(x0 + 3*h)) ./ (2*h.^5);

end
