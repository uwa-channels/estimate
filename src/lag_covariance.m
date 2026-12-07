function R = lag_covariance(x, maxlag)
% LAG_COVARIANCE Covariance between the channels of a signal at lags 0 to maxlag.
%
% R = LAG_COVARIANCE(X, MAXLAG) returns the sample covariance of every pair
% of channels of X at the lags 0 to MAXLAG.  Each of the two slices of X
% has its own mean removed, and the sum is divided by the number of
% samples minus one.
%
% Inputs:
%    x                   - Signal (num_samples-by-M).
%    maxlag              - Largest lag [samples].
%
% Outputs:
%    R                   - Covariance (M-by-M-by-maxlag+1).  R(i, j, d+1) is
%                          the covariance of x(1+d:end, i) and x(1:end-d, j).
%
% Example:
%    R = lag_covariance(randn(1000, 2), 4);
%
% Other m-files required: None.
% Subfunctions: None.
% Toolbox required: None.
% MAT-files required: None.
%
% See also: fit_noise.m, noise_loss.m
%
% Author: Zhengnan Li, Claude (Fable 5.2)
% Email : uwa-channels@ofdm.link
%
% License: MIT
%
% Revision history:
%   - Dec.  6, 2026: Initial release.
%

[T, M] = size(x);
R = zeros(M, M, maxlag + 1);
for d = 0:maxlag
  a = x(1+d:end, :);
  b = x(1:end-d, :);
  n = T - d;
  R(:, :, d+1) = (a.' * b - n * mean(a, 1).' * mean(b, 1)) / (n - 1);
end

end
