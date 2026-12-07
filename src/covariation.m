function V = covariation(x, maxlag)
% COVARIATION Covariation between the channels of a signal at lags -maxlag to maxlag.
%
% V = COVARIATION(X, MAXLAG) returns, for every pair of channels of X and
% every lag d from -MAXLAG to MAXLAG, the mean over n of
% X(n, i) * s(X(n+d, j)), where s(y) = sign(y) * sqrt(abs(y)).  For
% impulsive noise this takes the place of the covariance, which does not
% exist.
%
% Inputs:
%    x                   - Signal (num_samples-by-M).
%    maxlag              - Largest lag [samples].
%
% Outputs:
%    V                   - Covariation (M-by-M-by-2*maxlag+1).  The lag d is
%                          at V(:, :, maxlag+1+d).
%
% Example:
%    V = covariation(randn(1000, 2), 4);
%
% Other m-files required: None.
% Subfunctions: None.
% Toolbox required: None.
% MAT-files required: None.
%
% See also: fit_impulsive_noise.m, impulsive_loss.m
%
% Author: Zhengnan Li, Claude (Fable 5.2)
% Email : uwa-channels@ofdm.link
%
% License: MIT
%
% Revision history:
%   - Dec.  6, 2026: Initial release.
%

s = sign(x) .* sqrt(abs(x));
[T, M] = size(x);
V = zeros(M, M, 2*maxlag + 1);
for d = -maxlag:maxlag
  n = (1 + max(-d, 0)):(T - max(d, 0));
  V(:, :, maxlag + 1 + d) = x(n, :).' * s(n + d, :) / numel(n);
end

end
