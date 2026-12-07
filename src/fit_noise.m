function [beta, info] = fit_noise(r, maxlag, maxiters)
% FIT_NOISE Fit the mixing coefficients of a Gaussian noise model.
%
% BETA = FIT_NOISE(R, MAXLAG) fits the noise model of noisegen
% (uwa-channels/matlab) to the noise recording R: noise on M channels that
% is a mixture of M white Gaussian sources, each filtered with MAXLAG+1
% taps.  BETA is scaled so that sum(BETA.^2, 'all') = M, which gives the
% generated noise a mean power of one per channel.
%
% BETA = FIT_NOISE(R, MAXLAG, MAXITERS) sets the number of iterations of
% the optimizer.
%
% [BETA, INFO] = FIT_NOISE(...) also returns details of the fit.
%
% The fit is inspired by NoiseModels.jl, the Julia package of Mandar Chitre
% (https://github.com/org-arl/NoiseModels.jl).  The method is that of
% M. Chitre, "Generating multichannel colored noise for underwater acoustic
% simulations," UComms 2024, as the GaussianNoiseModel of that package
% implements it: divide each channel by its standard deviation, estimate
% the covariance between the channels at the lags 0 to MAXLAG, and minimize
% the squared error between it and the covariance of the model, from
% BETA(i, i, 1) = 1, with L-BFGS.
%
% The Gaussian noise files of Zenodo record 21287414 were fitted in Julia
% with the L-BFGS of Optim.jl, stopped after 100 iterations.  That fit
% stops before it converges, so its result depends on every step of the
% optimizer.  The optimizer here follows Optim.jl 1.13 and LineSearches.jl
% 7.5 step for step, so that FIT_NOISE gives the published BETA from the
% same recording.  THIRD_PARTY_NOTICES.md has the licenses of the three
% packages.
%
% Inputs:
%    r                   - Noise recording (num_samples-by-M).
%    maxlag              - Largest lag of the model [samples].
%    maxiters            - L-BFGS iterations (default 100).
%
% Outputs:
%    beta                - Mixing coefficients (M-by-M-by-maxlag+1).
%    info                - Struct with details of the fit:
%      .s                - Standard deviation of each channel (M-by-1).
%      .Rbar             - Covariance between the channels of the
%                          recording, each divided by s, at the lags 0 to
%                          maxlag (M-by-M-by-maxlag+1).  Rbar(i, j, d+1)
%                          is the covariance of channel i at the sample
%                          n+d and channel j at the sample n.
%      .R                - The same covariance of the model, at that scale.
%      .loss0, .loss     - The loss sum((Rbar - R).^2, 'all') at the start
%                          and at the end.
%      .gradient         - Gradient of the loss at the end, with respect
%                          to the coefficients at the scale of Rbar.  It
%                          is zero where the fit has converged.
%      .iterations       - L-BFGS iterations done.
%      .evaluations      - Evaluations of the loss.
%
% Example:
%    r = filter([1 0.5], 1, randn(1e5, 2)) * [1 0.3; 0 1];
%    beta = fit_noise(r, 7);
%
% Other m-files required: None.
% Subfunctions: lag_covariance, noise_loss, lbfgs, hagerzhang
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

if nargin < 3
  maxiters = 100;
end
validateattributes(maxlag, 'numeric', {'scalar', 'integer', 'nonnegative'}, '', 'maxlag');
validateattributes(maxiters, 'numeric', {'scalar', 'integer', 'positive'}, '', 'maxiters');
validateattributes(r, 'numeric', {'2d', 'real', 'finite', 'nonempty'}, '', 'r');
assert(size(r, 1) > maxlag + 1, 'fit_noise:samples', 'r needs more than maxlag + 1 samples.');

x = r - mean(r, 1);
s = std(x, 0, 1).';
s(s < 1e-6) = 1;    % A channel that is almost zero keeps its scale
x = x ./ s.';
M = size(x, 2);

Rbar = lag_covariance(x, maxlag);
beta = zeros(M, M, maxlag + 1);
beta(:, :, 1) = eye(M);
[beta, info] = lbfgs(@(b) noise_loss(b, Rbar), beta, maxiters);
info.s = s;
info.Rbar = Rbar;
[~, info.gradient, info.R] = noise_loss(beta, Rbar);

% Undo the division by s, then scale the channel
% powers s(i)^2 * sum(beta(i, :, :).^2) together to a sum of M.
kappa = sqrt(M / sum(s.^2 .* sum(beta.^2, [2 3])));
beta = beta .* (kappa * s);

end


function R = lag_covariance(x, maxlag)
% Sample covariance of every pair of channels of x at the lags 0 to maxlag:
% R(i, j, d+1) is the covariance of x(1+d:end, i) and x(1:end-d, j).  Each
% of the two slices has its own mean removed, and the sum is divided by the
% number of samples minus one.
[T, M] = size(x);
R = zeros(M, M, maxlag + 1);
for d = 0:maxlag
  a = x(1+d:end, :);
  b = x(1:end-d, :);
  n = T - d;
  R(:, :, d+1) = (a.' * b - n * mean(a, 1).' * mean(b, 1)) / (n - 1);
end
end


function [f, g, R] = noise_loss(beta, Rbar)
% Loss of the Gaussian noise model of NoiseModels.jl, its gradient g with
% respect to beta, and the lag covariance R of the model:
%   f = sum over i, j, d of (Rbar(i, j, d+1) - R(i, j, d+1))^2, with
%   R(i, j, d+1) = sum over k, l of beta(i, k, l) * beta(j, k, l+d).
% R is the lag covariance (see lag_covariance) of the noise that noisegen
% makes from beta.  The sums over the lags are correlations, computed here
% with FFTs, and the gradient is in closed form:
%   g(a, b, m) = -2 * sum over j, d of E(a, j, d) * beta(j, b, m+d)
%                -2 * sum over i, d of E(i, a, d) * beta(i, b, m-d),
% with E = Rbar - R.
L = size(beta, 3) - 1;
nfft = 2^nextpow2(2*L + 1);    % No aliasing of the lags -L to L
B = fft(beta, nfft, 3);
R = real(ifft(pagemtimes(conj(B), 'none', B, 'transpose'), [], 3));
R = R(:, :, 1:L+1);
E = Rbar - R;
f = sum(E.^2, 'all');
if nargout > 1
  Eh = fft(E, nfft, 3);
  G = real(ifft(pagemtimes(conj(Eh), B) + pagemtimes(Eh, 'transpose', B, 'none'), [], 3));
  g = -2 * G(:, :, 1:L+1);
end
end


function [x, info] = lbfgs(fg, x, maxiters)
% L-BFGS of Optim.jl 1.13.3 with its defaults: memory 10, first step 1
% (InitialStatic), HagerZhang line search, inverse Hessian scaled by
% (dx'dg)/(dg'dg) from the second step on, and the default tolerances
% (gradient 1e-8; no tolerance on x and f).
m = 10;
shape = size(x);
x = x(:);
count = 0;
[f, g] = evaluate(x);
info.loss0 = f;
dx_history = zeros(numel(x), m);
dg_history = zeros(numel(x), m);
rho = zeros(m, 1);
k = 0;            % pseudo_iteration of Optim.jl: steps since the last reset
f_stalled = 0;
iteration = 0;
converged = max(abs(g)) <= 1e-8;
while ~converged && iteration < maxiters
  iteration = iteration + 1;
  k = k + 1;

  % Search direction: two-loop recursion over the last min(k-1, m) steps
  q = g;
  a = zeros(m, 1);
  for index = k-1:-1:max(k-m, 1)
    i = mod(index - 1, m) + 1;
    a(i) = rho(i) * (dx_history(:, i).' * q);
    q = q - a(i) * dg_history(:, i);
  end
  if k > 1
    i = mod(k - 2, m) + 1;
    q = (dx_history(:, i).' * dg_history(:, i)) / sum(dg_history(:, i).^2) * q;
  end
  for index = max(k-m, 1):k-1
    i = mod(index - 1, m) + 1;
    b = rho(i) * (dg_history(:, i).' * q);
    q = q + dx_history(:, i) * (a(i) - b);
  end
  s = -q;
  dphi_0 = g.' * s;
  if dphi_0 >= 0    % Not a descent direction: restart from the gradient
    k = 1;
    s = -g;
    dphi_0 = g.' * s;
  end

  [step, ok] = hagerzhang(@phidphi, 1, f, dphi_0);
  dx = step * s;
  x_previous = x; f_previous = f; g_previous = g;
  x = x + dx;
  if ~ok    % Line search failed: Optim.jl keeps this step and stops
    break
  end
  [f, g] = evaluate(x);

  f_stalled = (f_stalled + 1) * (f == f_previous);
  converged = all(x == x_previous) || max(abs(g)) <= 1e-8 || f_stalled > 1;

  dg = g - g_previous;
  rho_k = 1 / (dx.' * dg);
  if isinf(rho_k)
    k = 0;          % Forget the history
  else
    i = mod(k - 1, m) + 1;
    dx_history(:, i) = dx;
    dg_history(:, i) = dg;
    rho(i) = rho_k;
  end
end
info.loss = fg(reshape(x, shape));
info.iterations = iteration;
info.evaluations = count;
x = reshape(x, shape);

  function [value, gradient] = evaluate(point)
    [value, gradient] = fg(reshape(point, shape));
    gradient = gradient(:);
    count = count + 1;
  end

  function [phi, dphi] = phidphi(c)
    % Value and slope of the loss along the search direction s, at the step c
    [phi, gradient] = evaluate(x + c * s);
    dphi = gradient.' * s;
  end
end


function [alpha, ok] = hagerzhang(phidphi, c, phi_0, dphi_0)
% Line search of Hager and Zhang (2006) as in LineSearches.jl 7.5.1, with
% its defaults. PHIDPHI(C) returns the value and the slope at the step C.
% PHI_0 and DPHI_0 are those at step 0. OK is false where LineSearches.jl
% throws a LineSearchException; ALPHA is then the step it reports.
delta = 0.1; sigma = 0.9; rho = 5; epsilon = 1e-6; gamma = 0.66;
linesearchmax = 50; psi3 = 0.1;
iterfinitemax = 52;    % ceil(-log2(eps))
ok = true;
alpha = 0;
if dphi_0 >= eps * abs(phi_0)
  ok = false;
  return
elseif dphi_0 >= 0
  return
end
phi_lim = phi_0 + epsilon * abs(phi_0);

[phi_c, dphi_c] = phidphi(c);
iterfinite = 1;
while ~(isfinite(phi_c) && isfinite(dphi_c)) && iterfinite < iterfinitemax
  iterfinite = iterfinite + 1;
  c = c * psi3;
  [phi_c, dphi_c] = phidphi(c);
end
if ~(isfinite(phi_c) && isfinite(dphi_c))
  return
end
alphas = [0 c];
values = [phi_0 phi_c];
slopes = [dphi_0 dphi_c];

% Bracket a minimum (HZ, stages B0-B3). The first step is not tested for
% the Wolfe conditions, because it is not from an interpolation.
isbracketed = false;
ia = 1;
ib = 2;
iter = 1;
while ~isbracketed && iter < linesearchmax
  if dphi_c >= 0
    ib = numel(alphas);
    for i = ib-1:-1:1
      if values(i) <= phi_lim
        ia = i;
        break
      end
    end
    isbracketed = true;
  elseif values(end) > phi_lim
    [ia, ib] = bisect(1, numel(alphas));
    isbracketed = true;
  else
    cold = c;
    c = c * rho;
    [phi_c, dphi_c] = phidphi(c);
    iterfinite = 1;
    while ~(isfinite(phi_c) && isfinite(dphi_c)) && c > cold + eps(cold) && iterfinite < iterfinitemax
      iterfinite = iterfinite + 1;
      c = (cold + c) / 2;
      [phi_c, dphi_c] = phidphi(c);
    end
    if ~(isfinite(phi_c) && isfinite(dphi_c))
      alpha = cold;
      return
    end
    alphas(end+1) = c; values(end+1) = phi_c; slopes(end+1) = dphi_c; %#ok<AGROW>
  end
  iter = iter + 1;
end

% Shrink the bracket until a step satisfies the Wolfe conditions
while iter < linesearchmax
  a = alphas(ia);
  b = alphas(ib);
  if b - a <= eps(b)
    alpha = a;
    return
  end
  [iswolfe, iA, iB] = secant2(ia, ib);
  if iswolfe
    alpha = alphas(iA);
    return
  end
  A = alphas(iA);
  B = alphas(iB);
  if B - A < gamma * (b - a)
    ia = iA;
    ib = iB;
  else
    ic = probe((A + B) / 2);
    [ia, ib] = update(iA, iB, ic);
  end
  iter = iter + 1;
end
[~, i] = min(values);
alpha = alphas(i);
ok = false;

  % The nested functions below share alphas, values and slopes with the
  % code above. Their other variables have names that the code above does
  % not use, so that they stay local.

  function n = probe(step)
    n = numel(alphas) + 1;
    alphas(n) = step;
    [values(n), slopes(n)] = phidphi(step);
  end

  function tf = wolfe(n)
    % Wolfe conditions, or the approximate Wolfe conditions of HZ
    tf = (delta * dphi_0 >= (values(n) - phi_0) / alphas(n) && slopes(n) >= sigma * dphi_0) || ...
      ((2*delta - 1) * dphi_0 >= slopes(n) && slopes(n) >= sigma * dphi_0 && values(n) <= phi_lim);
  end

  function step = secant(n1, n2)
    step = (alphas(n1) * slopes(n2) - alphas(n2) * slopes(n1)) / (slopes(n2) - slopes(n1));
  end

  function [found, nA, nB] = secant2(na, nb)
    % HZ, stages S1-S4
    assert(slopes(na) < 0 && slopes(nb) >= 0, 'The search direction is not a direction of descent.');
    nc = probe(secant(na, nb));
    if wolfe(nc)
      [found, nA, nB] = deal(true, nc, nc);
      return
    end
    found = false;
    [nA, nB] = update(na, nb, nc);
    if nB == nc
      second = secant(nb, nB);
    elseif nA == nc
      second = secant(na, nA);
    end
    if (nA == nc || nB == nc) && alphas(nA) <= second && second <= alphas(nB)
      nc = probe(second);
      if wolfe(nc)
        [found, nA, nB] = deal(true, nc, nc);
        return
      end
      [nA, nB] = update(nA, nB, nc);
    end
  end

  function [na, nb] = update(na, nb, nc)
    % HZ, stages U0-U3: keep the two of three points that bracket a minimum
    if alphas(nc) < alphas(na) || alphas(nc) > alphas(nb)
      return
    end
    if slopes(nc) >= 0
      nb = nc;
    elseif values(nc) <= phi_lim
      na = nc;
    else
      [na, nb] = bisect(na, nc);
    end
  end

  function [na, nb] = bisect(na, nb)
    % HZ, stage U3 with theta = 0.5
    while alphas(nb) - alphas(na) > eps(alphas(nb))
      nd = probe((alphas(na) + alphas(nb)) / 2);
      if slopes(nd) >= 0
        nb = nd;
        return
      end
      if values(nd) <= phi_lim
        na = nd;
      else
        nb = nd;
      end
    end
  end
end
