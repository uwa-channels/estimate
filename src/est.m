function [h_hat_store, theta_hat_store, error] = est(data, params)
% EST Estimate a time-varying underwater acoustic channel.
%
% [H_HAT, THETA_HAT] = EST(DATA, PARAMS) estimates the time-varying impulse
% response H_HAT of a single-carrier recording, one adaptive filter per
% receiver, together with the phase THETA_HAT tracked by a second-order PLL.
% The known symbols DATA.d are transmitted N times back to back.  EST
% downshifts DATA.r to baseband, aligns it on the first correlation peak of
% the first PARAMS.sync_length symbols, resamples it, and runs the adaptive
% filter over the N repetitions.
%
% [H_HAT, THETA_HAT, ERROR] = EST(DATA, PARAMS) also returns the a priori
% estimation error.
%
% Inputs:
%    data                - Struct with the recording and the known symbols:
%      .Fs               - Sampling rate of data.r [Hz].
%      .R                - Symbol rate [Baud].
%      .fc               - Center frequency [Hz].
%      .d                - Known data symbols (num_symbols-by-1).
%      .r                - Received passband signal (num_samples-by-M).
%    params              - Struct with the estimator settings:
%      .nsd              - Samples per symbol in the delay domain.
%      .nst              - Samples per symbol in the time domain, i.e. how
%                          often H_HAT is stored (e.g. 1/100).
%      .M                - Number of receivers; must equal size(data.r, 2).
%      .N                - Number of repetitions of data.d to process.
%      .K_1              - Anti-causal filter length [symbols].
%      .K_2              - Causal filter length [symbols].
%      .delta            - Synchronization fine adjustment [samples of Fs].
%      .sync_length      - Number of leading symbols used to synchronize.
%      .delay_tracking   - true to track the delay drift as well as the phase.
%      .nslr             - Interpolation oversampling, Tr = Ts / nslr
%                          (used when delay_tracking is true).
%      .optim            - Adaptive algorithm: 1 LMS, 2 RLS, 3 SFTF,
%                          4 the alternative method (below).
%      .mu               - LMS step size (optim 1).
%      .lambda           - Forgetting factor (optim 2, 3 and 4).
%      .regularization   - Initial regularization (optim 2 and 3).
%      .conversion       - Initial conversion factor (optim 3).
%      .Kf_1, .Kf_2      - Proportional and integral PLL gains.
%
% Outputs:
%    h_hat_store         - Complex baseband impulse responses
%                          ((K_1+K_2)*nsd-by-M-by-num_snapshots).  The delay
%                          axis is sampled at R*nsd and the time axis at
%                          R*nst.  The initial convergence period (20*K
%                          symbols for LMS, 2*K for RLS and SFTF, and
%                          K + 5/(1-lambda) for the alternative method,
%                          with K = K_1+K_2) is discarded.  H_HAT is normalized
%                          so that its energy over the taps and the M
%                          receivers, averaged over time, is M/nsd: a
%                          unit-power signal in the band of the estimate,
%                          replayed through all M receivers over the full
%                          length, gives output powers that sum to M.
%    theta_hat_store     - Tracked phase [rad] (M-by-num_samples), sampled at
%                          R*nsd.  It starts at the instant of the first
%                          snapshot of h_hat_store and spans the same time:
%                          theta_hat_store(:, 1 + i*nsd/nst) is the phase
%                          that the estimator used together with
%                          h_hat_store(:, :, 1+i).
%                          With delay tracking, est reads the recording at
%                          t - theta_hat/(2*pi*fc) and removes the phase,
%                          which resamples the passband recording by
%                          1 - theta_hat'/(2*pi*fc), a factor that changes
%                          with time.  A recording resampled by f gives
%                          the ramp 2*pi*fc*(1 - f)*t.
%                          Save it as phi_hat when delay_tracking is true, and
%                          as theta_hat otherwise.
%    error               - A priori estimation error (num_samples-by-M),
%                          including the convergence period.
%
% The alternative method (optim 4) has one update for each symbol d(n).
% The response to that symbol fills the K*nsd received samples around it,
% the vector v[n].  The method subtracts from the aligned v[n] what the
% other symbols put there according to the present estimate, and averages
% what is left, times conj(d(n)), into the estimate with the weight
% 1 - lambda:
%
%    v_0   = v[n] - sum over m ~= 0 of h_m*d(n-m)
%    d_hat = h_0'*v_0 / (h_0'*h_0)
%    e     = d(n) - d_hat
%    psi   = imag(h_0'*v[n] / (h_0'*h_0) * conj(e))
%    theta[n+1] = theta[n] + Kf_1*psi + Kf_2*(sum of psi)
%    h_0   = lambda*h_0 + (1 - lambda)*v_0*conj(d(n))
%
% h_m is h_0 moved by m symbols.  EST aligns each sample of v[n] with its
% own phase, as it does for the other algorithms: without delay tracking
% it removes that phase, and with delay tracking it also reads the sample
% at t - phase/(2*pi*fc), which resamples v[n].  The phase of a sample is
% the tracked one up to the symbol d(n), and after it that phase extended
% at the frequency of the loop.  The phase detector psi has a gain of 1
% for each receiver and one update for each symbol; that of the other
% algorithms has a gain near 1/M and nsd updates.  ERROR holds the error
% of the newest nsd samples of each update, which no earlier update has
% used.
%
% Example:
%    See examples/estimate.m.
%
% Other m-files required: None.
% Subfunctions: update_lms, update_rls, validate_inputs
% Toolbox required: Signal Processing Toolbox (for resample, xcorr, findpeaks).
% MAT-files required: None.
%
% See also: plots.m, examples/estimate.m
%
% Author: Zhengnan Li, Claude (Opus 5.5)
% Email : uacr@ofdm.link
%
% License: MIT
%
% Revision history:
%   - Oct. 26, 2026: Documented the inputs and outputs.
%   - Oct. 26, 2026: Removed the unimplemented optimizer 4.
%   - Nov.  9, 2026: Normalized h_hat to energy M/nsd, as the released
%                    channel files are.
%   - Nov. 27, 2026: Started theta_hat_store at the loop index of the first
%                    kept snapshot of h_hat_store.  The phase was trimmed
%                    from loop index 0 and h_hat_store from its first
%                    snapshot, at K_2 symbols or later, so the phase started
%                    earlier than h_hat_store, by 150 ms in the released
%                    pink files.
%   - Dec.  9, 2026: Documented that the phase of delay tracking is a
%                    resampling factor that changes with time.
%   - Dec. 10, 2026: RLS keeps one matrix P for all receivers, which have the
%                    same input, in place of M equal copies, and keeps it as
%                    nsd blocks, one for the taps of each phase, because the
%                    input is zero between the symbols.  The update has
%                    M*nsd^2 times fewer operations.  The estimate is the
%                    same but for rounding.
%   - Dec. 13, 2026: Added the alternative method as optimizer 4.
%   - Dec. 15, 2026: The prediction, and the update of LMS, use only the taps
%                    of the phase that has the symbols, as RLS does since
%                    Dec. 10: nsd times fewer operations, the same estimate
%                    but for rounding.
%

%% Check inputs
validate_inputs(data, params);

%% Unpack data and parameters
Fs = data.Fs;           % Original data sampling rate [samples per second]
R = data.R;             % Symbol rate [Baud]
fc = data.fc;           % Center frequency [Hz]
d = data.d;             % Data symbols, num_symbols x 1
r = data.r;             % Received data symbols, num_channels x num_samples

nsd = params.nsd;       % Number of samples per symbol, in delay domain
nst = params.nst;       % Number of samples per symbol, in time domain
M = params.M;           % Number of receiving channels
N = params.N;           % Number of data repeats
delay_tracking = params.delay_tracking;

K_1 = params.K_1;       % Number of symbols to the left (anti-causal)
K_2 = params.K_2;       % Number of symbols to the right (causal)
K = K_1 + K_2;          % Total number of symbols
L = K*nsd;              % Filter length

delta = params.delta;   % Synchronization fine adjustment
Ts = 1 / (R * nsd);     % Sample interval, delay [second]
Tr = Ts / params.nslr;

sync_length = params.sync_length;

if params.delay_tracking
  fs = 1/Tr;
else
  fs = 1/Ts;
end

col = (1:M).';          % Dummy variable for finding indices

optim = params.optim;
if optim == 1                     % LMS
  mu = params.mu;
elseif optim == 2                 % RLS
  lambda = params.lambda;
  % The receivers have the same input, so one matrix P serves all of them.
  % The input is zero between the symbols, so P is zero between taps of
  % different phases: P{j} is its block for the taps j:nsd:end.  The loop
  % starts at phase nsd, so phase j waits mod(j, nsd) samples for its first
  % update, and each sample divides P by lambda.
  P = cell(1, nsd);
  for j = 1:nsd
    P{j} = (1/lambda)^mod(j, nsd) / params.regularization * eye(K);
  end
elseif optim == 3                 % SFTF
  lambda = params.lambda;
  inv_delta = params.regularization;
  gaminv = params.conversion * ones(1,M);
  w = zeros(L,M);
  uN = zeros(L,M);
  wf = zeros(L,M); % forward prediction vector wf
  wb = zeros(L,M); % backward prediction vector wb
  g  = zeros(L,M); % gain vector
  xifinv = lambda/inv_delta * ones(1,M); % forward prediction energy
  xib = inv_delta/lambda^(L+1) * ones(1,M); % backward prediction energy
  k = [1.5 2.5 1]; % gains for convex combinations
elseif optim == 4                 % Alternative method
  lambda = params.lambda;
  P = 2^nextpow2(2*L - 1);          % Length of its FFTs
end

Kf_1 = params.Kf_1;     % PLL coefficients 1
Kf_2 = params.Kf_2;     % PLL coefficients 2

%% Downshift, resample, find correlation peaks, and align the signal
% Downshift
v_bb = r .* exp(-1j * 2 * pi * fc * (0:size(r, 1)-1).' ./ Fs);

% Find correlation peaks
[p, q] = rat(Fs/R);
[xcor, lags] = xcorr(v_bb(:, 1), resample(d(1:sync_length), p, q));
xcor = abs(xcor) / max(abs(xcor));
xcor(lags<0) = [];
[~, locs] = findpeaks(xcor, 'MinPeakHeight', 0.3, ...
  'MinPeakDistance', length(d) * (Fs/R) - 100);
% lags(lags<0) = [];
% figure, hold on, plot(lags, xcor)
% plot(lags(locs), xcor(locs), 'x');

% Align the signal
v_bb = v_bb(locs(1)+delta:end, :);

% Resample
[up, down] = rat(fs / Fs);
v = resample(v_bb, up, down, 'Dimension', 1);

size_v = size(v);
col_offset = (col-1)*size_v(1);

% Normalize the signal
powers = sum(abs(v).^2, 1) ./ size(v, 1);
v = v ./ sqrt(sum(powers));

%% Channel estimation loop
d_all = zeros(N*length(d)*nsd, 1);
% Repeat the data symbols
d_all(1:nsd:end) = repmat(d, N, 1);

% Pre-allocation
h_hat_store = zeros(K*nsd, M, floor((length(d)*N-K)*nst));
snap_n = zeros(1, size(h_hat_store, 3));   % Loop index n of each snapshot
h_hat = zeros(K*nsd, M);
theta_hat = zeros(M, length(d_all)-K_1*nsd);
sum_psi = zeros(M, 1);

% Loop over the data symbols
count = 1;
error = zeros(length(d_all)-K*nsd,M);
for n = K_2*nsd : length(d_all) - K_1*nsd
  if mod(n/nsd, 10000) == 0
    fprintf("n = %d\n", n/nsd);
  end

  % Save the data every 1/nst samples
  if mod(n/nsd, 1/nst) == 0
    h_hat_store(:, :, count) = h_hat;
    snap_n(count) = n;
    count = count + 1;
  end

  if optim == 4
    % One update for each symbol.  d_all(n) is a symbol when n - 1 is a
    % multiple of nsd.  The update needs the L - 1 samples of d_all before
    % and after, and its last sample is not after the last one of this loop.
    theta_hat(:, n+1) = theta_hat(:, n);
    if mod(n-1, nsd) == 0 && n >= L && n + K_2*nsd - 1 <= length(d_all) - K_1*nsd
      % v[n]: the L samples that hold the response to d_all(n).  Each
      % sample is aligned with its own phase, as the other algorithms align
      % theirs: the tracked phase up to this symbol, and after it that
      % phase extended at the frequency of the loop, Kf_2 * sum_psi for
      % each symbol.
      t = n - K_1*nsd + (0:L-1).';
      phase = theta_hat(:, min(t, n)).' + max(t - n, 0) .* (Kf_2 / nsd * sum_psi.');
      if ~delay_tracking
        y = v(t, :);
      else
        tn = t*Ts - phase ./ (2 * pi * fc);
        idx = floor(tn / Tr);
        alpha = tn/Tr - idx;
        y = (1 - alpha) .* v(idx + col_offset.') + alpha .* v(idx + 1 + col_offset.');
      end
      y = y .* exp(-1j * phase);
      % What all the symbols put on these samples: the convolution of h_0
      % with d_all, where every tap has its symbol.  h_hat is conj(h_0).
      % The FFT has L*log(L) operations for each receiver; the sum has L*K.
      h_0 = conj(h_hat);
      s = ifft(fft(h_0, P, 1) .* fft(d_all(n-L+1:n+L-1), P), [], 1);
      s = s(L:2*L-1, :);
      error(n-K_2*nsd+(1:nsd), :) = y(L-nsd+1:L, :) - s(L-nsd+1:L, :);
      v_0 = y - s + h_0 * d_all(n);
      energy = max(sum(abs(h_0).^2, 1), realmin);   % h_0 is zero at the start
      d_hat = sum(conj(h_0) .* v_0, 1) ./ energy;
      e = d_all(n) - d_hat;
      psi = imag(sum(conj(h_0) .* y, 1) ./ energy .* conj(e)).';
      sum_psi = sum_psi + psi;
      theta_hat(:, n+1) = theta_hat(:, n) + Kf_1 .* psi + Kf_2 .* sum_psi;
      h_hat = conj(lambda * h_0 + (1 - lambda) * v_0 * conj(d_all(n)));
    end
    continue
  end

  window = -K_2*nsd + (K*nsd:-1:1) + n;
  x = d_all(window);
  % The input is zero between the symbols: only the taps of phase j have
  % symbols, so the prediction and the updates use those taps alone.
  j = mod(n-1, nsd) + 1;
  taps = j:nsd:L;

  if ~delay_tracking   % Without delay tracking
    v_hat = h_hat(taps, :)' * x(taps);
    v_tilde = v(n, :).' .* exp(-1j * theta_hat(:, n));
    err = v_tilde - v_hat;
  else                        % With delay tracking
    v_hat = h_hat(taps, :)' * x(taps);
    tn = n*Ts - theta_hat(:, n) ./ (2 * pi * fc);
    idx = floor(tn / Tr);
    alpha = tn/Tr - idx;
    y = (1 - alpha) .* v(idx + col_offset) + alpha .* v(idx + 1 + col_offset);
    v_tilde = y .* exp(-1j * theta_hat(:, n));
    err = v_tilde - v_hat;
  end
  error(n-K_2*nsd+1,:) = err;

  % Adaptation
  if optim == 1
    h_hat(taps, :) = h_hat(taps, :) + update_lms(x(taps), err, mu);
  elseif optim == 2
    [W, P{j}] = update_rls(x(taps), err, lambda, nsd, P{j});
    h_hat(taps, :) = h_hat(taps, :) + W;
  elseif optim == 3
    inp = x(1) .* ones(1, M); % Input
    fa = inp - sum(uN.*wf);       % a-priori forward error
    f  = fa ./ gaminv;            % a-posteriori forward error
    % Order and time update of gain vector
    g1 = [zeros(1,M);g] + conj(fa) .* xifinv ./ lambda .* [ones(1,M);-wf];
    v1 = g1(L+1,:);
    v2 = g1(1,:);
    gaminva = gaminv + v2 .* conj(fa);
    xifinv = xifinv ./ lambda - abs(v2).^2 ./ gaminva;
    wf = wf + f .* g;
    ba1 = lambda * xib .* v1;
    ba2 = uN(L,:) - sum([inp; uN(1:L-1,:)] .* wb);
    ba3_1 = ba2 * k(1) + ba1 * (1-k(1));
    ba3_2 = ba2 * k(2) + ba1 * (1-k(2));
    ba3_3 = ba2 * k(3) + ba1 * (1-k(3));
    gaminv1 = gaminva - v1 .* conj(ba3_3);
    b_1 = ba3_1 ./ gaminv1;
    b_2 = ba3_2 ./ gaminv1;
    xib = lambda * xib + b_2 .* conj(ba3_2);
    g = g1(1:L,:) + v1 .* wb;
    wb = wb + b_1 .* g;
    gaminv = 1./(lambda^(L) * xifinv .* xib);
    uN = [inp; uN(1:L-1,:)];
    ep = err.' ./ gaminv;    % a-posteriori estimation error
    w = w + conj(ep) .* g;   % time-update of weight vector
    h_hat = w;
  end

  % PLL updates
  % psi = -imag(v_hat .* conj(err));
  psi = -imag(v_tilde .* conj(err));
  % psi = imag(v_tilde .* conj(v_hat));
  % psi = imag(err .* conj(v_hat));
  sum_psi = sum_psi + psi;
  theta_hat(:, n+1) = theta_hat(:, n) + Kf_1 .* psi + Kf_2 .* sum_psi;
end

h_hat_store = conj(h_hat_store);
if optim == 1
  first = ceil(20*K*nst);   % LMS converges after 20 * K
elseif optim == 4
  % The estimate starts L samples late and nears the response as
  % 1 - lambda^n: five time constants
  first = ceil((K + 5/(1-lambda))*nst);
else
  first = ceil(2*K*nst);    % RLS and SFTF converge sooner
end

% Keep the phase from the loop index of the first kept snapshot, so that
% h_hat_store(:, :, 1+i) and theta_hat_store(:, 1 + i*nsd/nst) come from the
% same iteration n of the loop.
h_hat_store = h_hat_store(:, :, first:end-1); % Ignore last sample due to phase
n0 = snap_n(first);
theta_hat_store = theta_hat(:, n0 : n0 + floor(size(h_hat_store,3)*nsd/nst) - 1);

%% Normalize the h_hat
% Scale h_hat so that a unit-power signal in the band of the estimate,
% replayed through all M receivers over the full length of the channel,
% gives output powers that sum to M.  The response fills 1/nsd of the delay
% band, so the energy over the taps and the M receivers, averaged over time,
% is M/nsd.  Each receiver keeps its power relative to the others.
T = size(h_hat_store, 3);
P_tot = sum(abs(h_hat_store(:)).^2) / T * nsd;
factor = sqrt(M / P_tot);
h_hat_store = factor * h_hat_store;

end

%% Update functions
function W = update_lms(input, err, mu)
W = mu * input .* err';
end

function [W, P] = update_rls(input, err, lambda, nsd, P)
% INPUT and P are those of the taps of one phase.  Their next update is nsd
% samples later, and each sample divides P by lambda.
common = (1/lambda) * (P * input);
kal = common / (1 + input' * common);
P = (1/lambda)^nsd * (P - kal * (input' * P));
W = kal * err';
end

% function [W, P] = update_symrls(inputs, errors, lambda, P)
% pin = pagemtimes(P, inputs);
% kal = pin / (lambda + pagemtimes(pagectranspose(inputs), pin));
% P = (1/lambda) * triu(P - pagemtimes(kal, pagectranspose(pi)));
% W = squeeze(pagemtimes(kal, pagectranspose(errors)));
% end

%% Validate inputs
function validate_inputs(data, params)

% Check data
assert(all(isfield(data, {'Fs', 'R', 'fc', 'd', 'r'})), ...
  'The struct "data" does not have all required fields.');

% Check params
assert(all(isfield(params, {'nsd', 'nst', 'M', 'N', ...
  'K_1', 'K_2', 'Kf_1', 'Kf_2', 'delta', 'delay_tracking'})), ...
  'The struct "params" does not have all required fields.');

if params.optim == 1
  assert(all(isfield(params, {'mu'})), ...
    'Optimizer 1 does not have all required parameters.');
  convergence_period = 20 * (params.K_1 + params.K_2) * params.nsd;
elseif params.optim == 2
  assert(all(isfield(params, {'lambda', 'regularization'})), ...
    'Optimizer 2 does not have all required parameters.');
  convergence_period = 2 * (params.K_1 + params.K_2) * params.nsd;
elseif params.optim == 3
  assert(all(isfield(params, {'lambda', 'regularization', 'conversion'})), ...
    'Optimizer 3 does not have all required parameters.');
  convergence_period = 2 * (params.K_1 + params.K_2) * params.nsd;
elseif params.optim == 4
  assert(all(isfield(params, {'lambda'})), ...
    'Optimizer 4 does not have all required parameters.');
  validateattributes(params.lambda, 'numeric', {'scalar', 'positive', '<', 1}, ...
    '', 'params.lambda (forgetting factor of the alternative method)');
  convergence_period = (params.K_1 + params.K_2 + 5 / (1 - params.lambda)) * params.nsd;
else
  error('Invalid optimizer option.');
end


% Validate data
validateattributes(data.Fs, 'numeric', {'scalar', 'positive', 'finite'}, ...
  '', 'data.Fs (signal sampling rate [samples per second])');
validateattributes(data.R, 'numeric', {'scalar', 'positive', 'finite'}, ...
  '', 'data.R (signal symbol rate [Baud])');
validateattributes(data.fc, 'numeric', {'scalar', 'positive', 'finite'}, ...
  '', 'data.fc (signal center frequency [Hz])');
validateattributes(data.d, 'numeric', {'ncols', 1, 'finite'}, ...
  '', 'data.d (data vector, n_data x 1)');
validateattributes(data.r, 'numeric', {'ncols', params.M}, ...
  '', 'data.r (signal samples, n_samples x number of receivers)');

% Validate params
validateattributes(params.N, 'numeric', {'scalar', 'positive', 'integer', ...
  '<=', floor(size(data.r, 1) / length(data.d) / (data.Fs / data.R)), ...
  '>=', ceil((convergence_period+params.K_1*params.nsd)/length(data.d))}, ...
  '', 'params.N (number of repeatations of the data symbols)');
validateattributes(params.nsd, 'numeric', {'scalar', '>=', 1, '<=', data.Fs/data.R}, ...
  '', 'params.nsd (number of samples per symbol in delay domain)');
validateattributes(params.nst, 'numeric', {'scalar', '>=', 1/(length(data.d)*params.N), '<=', params.nsd}, ...
  '', 'params.nst (number of samples per symbol in time domain)');
validateattributes(params.M, 'numeric', {'scalar', 'positive', 'finite'}, ...
  '', 'params.M (number of receivers)');
validateattributes(params.K_1, 'numeric', {'scalar', 'nonnegative', 'finite'}, ...
  '', 'params.K_1 (length of the channel estimator, anti-causal)');
validateattributes(params.K_2, 'numeric', {'scalar', 'nonnegative', 'finite'}, ...
  '', 'params.K_2 (length of the channel estimator, causal');
validateattributes(params.delta, 'numeric', {'scalar', 'finite'}, ...
  '', 'params.delta (fractionasl spacing adjustment)');
if params.optim == 1
  validateattributes(params.mu, 'numeric', {'scalar', 'positive', 'finite'}, ...
    '', 'params.mu (LMS update factor)');
elseif params.optim == 2
  validateattributes(params.lambda, 'numeric', {'scalar', 'positive', 'finite'}, ...
    '', 'params.lambda (RLS forgetting factor)');
  validateattributes(params.regularization, 'numeric', {'scalar', 'positive', 'finite'}, ...
    '', 'params.lambda (RLS regularization factor)');
elseif params.optim == 3
  validateattributes(params.lambda, 'numeric', {'scalar', 'positive', 'finite'}, ...
    '', 'params.lambda (SFTF forgetting factor)');
  validateattributes(params.regularization, 'numeric', {'scalar', 'positive', 'finite'}, ...
    '', 'params.lambda (SFTF regularization factor)');
  validateattributes(params.conversion, 'numeric', {'scalar', 'positive', 'finite'}, ...
    '', 'params.lambda (SFTF conversion factor)');
elseif params.optim ~= 4
  error('Invalid params.optim.')
end
validateattributes(params.Kf_1, 'numeric', {'scalar', 'finite'}, ...
  '', 'params.Kf_1 (PLL coefficient)');
validateattributes(params.Kf_2, 'numeric', {'scalar', 'finite'}, ...
  '', 'params.Kf_2 (PLL coefficient)');
validateattributes(params.delay_tracking, 'logical', {}, '', 'params.delay_tracking');

end

% [EOF]
