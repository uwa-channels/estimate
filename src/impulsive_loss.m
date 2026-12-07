function [f, g] = impulsive_loss(beta, z, Vbar)
% IMPULSIVE_LOSS Loss of the impulsive noise fit and its gradient.
%
% [F, G] = IMPULSIVE_LOSS(BETA, Z, VBAR) mixes the white noise Z with BETA
% (see mix_noise.m) and returns the norm F of the difference between the
% covariation of the result (see covariation.m) and VBAR, and the gradient
% G of F with respect to BETA.  The gradient is in closed form.
%
% Inputs:
%    beta                - Mixing coefficients (M-by-M-by-2*maxlag+1).
%    z                   - White noise (num_samples+2*maxlag+1-by-M).
%    Vbar                - Covariation to fit (M-by-M-by-2*maxlag+1).
%
% Outputs:
%    f                   - Loss.
%    g                   - Gradient of f with respect to beta, of its size.
%
% Example:
%    beta = zeros(2, 2, 5);  beta(:, :, 3) = eye(2);
%    [f, g] = impulsive_loss(beta, randn(1005, 2), zeros(2, 2, 5));
%
% Other m-files required: mix_noise.m, covariation.m
% Subfunctions: None.
% Toolbox required: None.
% MAT-files required: None.
%
% See also: fit_impulsive_noise.m
%
% Author: Zhengnan Li, Claude (Fable 5.2)
% Email : uwa-channels@ofdm.link
%
% License: MIT
%
% Revision history:
%   - Dec.  6, 2026: Initial release.
%

maxlag = (size(Vbar, 3) - 1) / 2;
x = mix_noise(z, beta);
T = size(x, 1);
D = covariation(x, maxlag) - Vbar;
f = sqrt(sum(D.^2, 'all'));

if nargout > 1
  s = sign(x) .* sqrt(abs(x));
  first = zeros(size(x));     % Through x(n, i), the first factor of the covariation
  second = zeros(size(x));    % Through x(n+d, j), the argument of s
  for d = -maxlag:maxlag
    n = (1 + max(-d, 0)):(T - max(d, 0));
    W = D(:, :, maxlag + 1 + d) / (f * numel(n));
    first(n, :) = first(n, :) + s(n + d, :) * W.';
    second(n + d, :) = second(n + d, :) + x(n, :) * W;
  end
  gx = first + second .* (0.5 ./ sqrt(abs(x)));    % 0.5/sqrt(abs(y)) is the derivative of s
  g = zeros(size(beta));
  for k = 1:size(beta, 3)
    g(:, :, k) = gx.' * z(k:k+T-1, :);
  end
end

end
