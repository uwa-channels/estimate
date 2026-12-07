function [beta, info] = fit_impulsive_noise(r, maxlag, alpha, seed)
% FIT_IMPULSIVE_NOISE Fit the mixing coefficients of an impulsive noise model.
%
% BETA = FIT_IMPULSIVE_NOISE(R, MAXLAG, ALPHA) fits the model
%   w(n, i) = sum over j, k of BETA(i, j, k) * z(n+k-1, j),
% with z white symmetric alpha-stable noise of characteristic exponent
% ALPHA, to the noise recording R.  The lags of BETA are -MAXLAG to MAXLAG,
% and the start value is the identity at lag 0.  noisegen of
% uwa-channels/matlab generates noise from BETA and ALPHA.
%
% BETA is scaled so that the pseudo-powers of the M channels of the
% generated noise sum to M.  The pseudo-power 2*c^2, with c the scale
% parameter, takes the place of the variance, which does not exist.  The
% fit brings every channel of R to the same scale first, so BETA does not
% keep the power of one channel relative to another.
%
% BETA = FIT_IMPULSIVE_NOISE(R, MAXLAG, ALPHA, SEED) sets the seed of the
% random draws.
%
% [BETA, INFO] = FIT_IMPULSIVE_NOISE(...) also returns details of the fit.
%
% The fit is inspired by NoiseModels.jl, the Julia package of Mandar Chitre
% (https://github.com/org-arl/NoiseModels.jl), which has the Gaussian
% model.  The method is that of M. Chitre, "Generating multichannel colored
% impulsive noise" (under review).  The statistic of the fit is the
% covariation: for the channels i and j and the lag d, the mean over n of
% x(n, i) * s(x(n+d, j)), with s(y) = sign(y) * sqrt(abs(y)).  For
% impulsive noise it takes the place of the covariance, which does not
% exist.  The loss is the norm of the difference between the covariation
% of the model noise and that of the recording.  The fit moves BETA down
% the gradient of the loss on draws of z, until the loss on a large draw is
% below a threshold, for 10 draws at most.  The steps and their constants
% are those of the fit that made the impulsive noise file (red_noise) of
% Zenodo record 21287414.  As in that fit, the recording is brought to
% unit scale first (each channel has its median removed and is divided by
% its median absolute value), and z has the scale 1.  That fit did not
% scale BETA at the end; the published file has the scaling above.  The
% draws are random, so BETA depends on SEED and on the random number
% generator, and it is not equal to the published BETA, which is from other
% draws.  When the loss is still above the threshold after the last draw,
% the fit returns that BETA with a warning.  With some seeds the fit
% diverges, and the loss is then far above the threshold; use another seed.
%
% Inputs:
%    r                   - Noise recording (num_samples-by-M).
%    maxlag              - Largest lag of the model [samples].
%    alpha               - Characteristic exponent of the noise, above 1.5
%                          and below 2.  The covariation of the fit does
%                          not exist at 1.5 and below.
%    seed                - Seed of the random number generator (default 1).
%
% Outputs:
%    beta                - Mixing coefficients (M-by-M-by-2*maxlag+1).
%    info                - Struct with details of the fit:
%      .loss             - The loss on the large draw, norm(V - Vbar).
%      .iterations       - Training draws used.
%      .scale            - Factor that scaled beta at the end.  beta/scale
%                          generates noise at the unit scale of Vbar.
%      .Vbar             - Covariation of the recording at unit scale
%                          (M-by-M-by-2*maxlag+1).  The lag d is at
%                          Vbar(:, :, maxlag+1+d).
%      .V                - Covariation of the noise of the model on the
%                          large draw, at that scale.
%
% Example:
%    r = randn(1e5, 2) ./ sqrt(-log(rand(1e5, 2)));   % heavy tails
%    beta = fit_impulsive_noise(r, 2, 1.7);
%
% Other m-files required: None.
% Subfunctions: covariation, impulsive_loss, mix, stable
% Toolbox required: None.
% MAT-files required: None.
%
% See also: fit_noise.m
%
% Author: Zhengnan Li, Claude (Fable 5.2)
% Email : uwa-channels@ofdm.link
%
% License: MIT
%
% Revision history:
%   - Dec.  6, 2026: Initial release.
%

if nargin < 4
  seed = 1;
end
validateattributes(maxlag, 'numeric', {'scalar', 'integer', 'nonnegative'}, '', 'maxlag');
validateattributes(alpha, 'numeric', {'scalar', 'real', '>', 1.5, '<', 2}, '', 'alpha');
validateattributes(seed, 'numeric', {'scalar', 'integer', 'nonnegative'}, '', 'seed');
validateattributes(r, 'numeric', {'2d', 'real', 'finite', 'nonempty'}, '', 'r');
assert(size(r, 1) > 2*maxlag + 1, 'fit_impulsive_noise:samples', ...
  'r needs more than 2*maxlag + 1 samples.');

% The constants of the fit of the published file
K = 50000;           % Samples of each training draw
eta = 0.01;          % Learning rate
theta = 1.5;         % Stop when the loss on the large draw is below this
rounds = 10;         % Largest number of training draws
steps = 3;           % Gradient steps on each training draw
n_check = 1e6;       % Samples of the large draw

stream = RandStream('mt19937ar', 'Seed', seed);
M = size(r, 2);
taps = 2*maxlag + 1;

% Unit scale: the median is 0 and the median absolute value is 1
x = r - median(r, 1);
x = x ./ median(abs(x), 1);
Vbar = covariation(x, maxlag);

beta = zeros(M, M, taps);
beta(:, :, maxlag + 1) = eye(M);
for iteration = 1:rounds
  z = stable(stream, alpha, K + taps, M);
  for step = 1:steps
    [~, ~, g] = impulsive_loss(beta, z, Vbar);
    beta = beta - eta * g;
  end
  [loss, V] = impulsive_loss(beta, stable(stream, alpha, n_check + taps, M), Vbar);
  if loss < theta
    break
  end
end
if loss >= theta
  warning('fit_impulsive_noise:threshold', ...
    'The loss is %.3g after %d draws, above the threshold of %.3g.', loss, rounds, theta);
end

% Scale BETA as the noise files of the library are scaled: the
% pseudo-powers of the M channels sum to M.  noisegen draws sources of
% pseudo-power 1, and then channel i of its noise has the pseudo-power
% sum(abs(BETA(i, :, :)).^ALPHA)^(2/ALPHA).
scale = sqrt(M / sum(sum(abs(beta).^alpha, [2 3]).^(2/alpha)));
beta = beta * scale;

info = struct('loss', loss, 'iterations', iteration, 'scale', scale, 'Vbar', Vbar, 'V', V);

end


function V = covariation(x, maxlag)
% Covariation of every pair of channels of x at the lags -maxlag to maxlag:
% V(i, j, maxlag+1+d) is the mean over n of x(n, i) * s(x(n+d, j)), with
% s(y) = sign(y) * sqrt(abs(y)).
s = sign(x) .* sqrt(abs(x));
[T, M] = size(x);
V = zeros(M, M, 2*maxlag + 1);
for d = -maxlag:maxlag
  n = (1 + max(-d, 0)):(T - max(d, 0));
  V(:, :, maxlag + 1 + d) = x(n, :).' * s(n + d, :) / numel(n);
end
end


function [f, V, g] = impulsive_loss(beta, z, Vbar)
% Loss f of the fit for the white noise z: the norm of the difference
% between the covariation V of z mixed with beta and Vbar.  g is the
% gradient of f with respect to beta, in closed form.
maxlag = (size(Vbar, 3) - 1) / 2;
x = mix(z, beta);
T = size(x, 1);
V = covariation(x, maxlag);
D = V - Vbar;
f = sqrt(sum(D.^2, 'all'));

if nargout > 2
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


function x = mix(z, beta)
% The noise of the model from the white noise z, as noisegen makes it:
% x(n, i) = sum over j, k of beta(i, j, k) * z(n+k-1, j)
n = size(z, 1) - size(beta, 3);
x = zeros(n, size(beta, 1));
for k = 1:size(beta, 3)
  x = x + z(k:k+n-1, :) * beta(:, :, k).';
end
end


function z = stable(stream, alpha, n, m)
% Symmetric alpha-stable variates of scale 1 (Chambers, Mallows and Stuck)
v = pi * (rand(stream, n, m) - 0.5);
w = -log(rand(stream, n, m));
z = sin(alpha*v) ./ cos(v).^(1/alpha) .* (cos((1 - alpha)*v) ./ w).^((1 - alpha)/alpha);
end
