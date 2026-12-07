classdef testNoise < matlab.unittest.TestCase
  % TESTNOISE Unit tests for the noise fits
  %
  % Each test makes its own noise.  None needs a recording.
  %
  % The statistics and the losses of the two fits, which are local functions
  % of them, against their definitions:
  %   testLagCovariance:   info.Rbar of fit_noise equals cov of the two
  %                        slices of the recording, each channel divided
  %                        by its standard deviation.
  %   testLossIsItsDefinition: info.R of fit_noise equals the covariance
  %                        of the model, written as the loops of
  %                        NoiseModels.jl, and info.loss equals the sum of
  %                        the squares of Rbar - R.
  %   testLossGradient:    info.gradient of fit_noise equals finite
  %                        differences of that loss, as the test computes
  %                        it.
  %   testCovariationIsItsDefinition: info.Vbar of fit_impulsive_noise
  %                        equals its definition, written as a loop, at a
  %                        negative, a zero and a positive lag, and
  %                        info.loss equals the norm of V - Vbar.
  %   testImpulsiveGradientSteps: for a recording that needs one draw only,
  %                        beta of fit_impulsive_noise is three steps of
  %                        0.01 down the gradient of the loss on that draw.
  %                        The test makes the draw and the loss itself,
  %                        with the gradient from finite differences.
  %
  % The Gaussian fit:
  %   testFitsGaussianNoise: fit_noise, on Gaussian noise mixed with known
  %                        coefficients, gives a model with the lag
  %                        covariance of that noise and with
  %                        sum(beta.^2) = M.
  %   testGeneratedNoiseHasInputStatistics: noise generated from the fitted
  %                        model has the lag covariance of the input.
  %   testFitsOneChannel:  a recording of one channel gives a
  %                        1-by-1-by-maxlag+1 model of unit power with the
  %                        autocovariance of the input.
  %   testGaussianScaling: the scaling of the noise files of the library.
  %                        The powers of the channels of the model sum to
  %                        M, each channel keeps its share of the power of
  %                        the recording, and the unit of the recording
  %                        does not change beta.
  %   testIterations:      maxiters is the number of iterations, 100 by
  %                        default, and more iterations give a lower loss.
  %   testRecoversArrayModel: on noise from a model of an array (band-pass
  %                        taps, correlation that decays with the distance
  %                        between the receivers, unequal powers), the
  %                        fitted model has the power of each receiver, the
  %                        lag covariance, and the spectrum in the band.
  %   testKeepsDirection:  with coefficients that are not symmetric in the
  %                        receivers or in the lag, the model has the lag
  %                        covariance of the input and not its transpose,
  %                        which is also its reverse in time.
  %
  % The impulsive fit:
  %   testFitsImpulsiveNoise: fit_impulsive_noise, on alpha-stable noise
  %                        mixed with known coefficients, reaches its
  %                        threshold.  Noise that the test mixes from a new
  %                        draw with the fitted coefficients has a loss
  %                        below the threshold too, and far below that of
  %                        the start value.
  %   testWarnsAboveThreshold: when the loss stays above the threshold, the
  %                        fit gives a warning and returns beta.
  %   testImpulsiveScaling: the scaling of the noise files of the library.
  %                        The pseudo-powers of the channels of the model
  %                        sum to M, the generated noise has these
  %                        pseudo-powers, and the unit of the recording
  %                        does not change beta.
  %   testImpulsiveSeed:   the same seed gives the same beta, and another
  %                        seed gives another.
  %
  % Both fits:
  %   testNoisegenRoundTrip: a fitted model, saved in the library format
  %                        and given to noisegen of uwa-channels/matlab,
  %                        generates noise with the statistics and the
  %                        scaling of the input, on the whole array and on
  %                        a subset.  Skipped when noisegen is not on the
  %                        path.
  %   testRejectsInvalidInputs: the two fits reject inputs that they cannot
  %                        use.
  %
  % Other m-files required: fit_noise.m, fit_impulsive_noise.m
  %                         noisegen.m from uwa-channels/matlab (one test)
  % Subfunctions: short_fit, finite_differences, mix, lag_covariance,
  %               covariation, model_covariance, stable,
  %               impulsive_recording, array_model, pseudo_power
  % Toolbox required: None.
  % MAT-files required: None.
  %
  % See also: fit_noise.m, fit_impulsive_noise.m
  %
  % Author: Zhengnan Li, Claude (Fable 5.2)
  % Email : uwa-channels@ofdm.link
  %
  % License: MIT
  %
  % Revision history:
  %   - Dec.  6, 2026: Initial release.

  methods (TestMethodSetup)
    function setRandomSeed(~)
      rng(1994);
    end
  end

  methods (Test)

    function testLagCovariance(testCase)
      x = randn(500, 3) .* [1 2 3] + 5;
      [~, info] = fit_noise(x, 4, 1);
      testCase.verifySize(info.Rbar, [3 3 5]);
      testCase.verifyEqual(info.s, std(x).', 'RelTol', 1e-12);
      for d = [0 4]
        c = cov(x(1+d:end, 2), x(1:end-d, 3)) / (info.s(2) * info.s(3));
        testCase.verifyEqual(info.Rbar(2, 3, d+1), c(1, 2), 'AbsTol', 1e-12);
      end
    end

    function testLossIsItsDefinition(testCase)
      [unscaled, info] = short_fit();
      testCase.verifyEqual(model_covariance(unscaled), info.R, 'AbsTol', 1e-12);
      testCase.verifyEqual(info.loss, sum((info.Rbar - info.R).^2, 'all'), 'RelTol', 1e-12);
    end

    function testLossGradient(testCase)
      [unscaled, info] = short_fit();
      loss = @(b) sum((info.Rbar - model_covariance(b)).^2, 'all');
      expected = finite_differences(loss, unscaled, 1e-6);
      testCase.verifyEqual(info.gradient, expected, 'AbsTol', 1e-6 * max(abs(expected), [], 'all'));
    end

    function testCovariationIsItsDefinition(testCase)
      [r, L, alpha] = impulsive_recording();
      [~, info] = fit_impulsive_noise(r, L, alpha);

      % The recording at unit scale
      x = r - median(r, 1);
      x = x ./ median(abs(x), 1);
      T = size(x, 1);
      testCase.verifySize(info.Vbar, [2 2 2*L+1]);
      for d = [-2 0 1]
        total = 0;
        count = 0;
        for n = 1:T
          if n + d >= 1 && n + d <= T
            total = total + x(n, 2) * sign(x(n+d, 1)) * sqrt(abs(x(n+d, 1)));
            count = count + 1;
          end
        end
        testCase.verifyEqual(info.Vbar(2, 1, L+1+d), total / count, 'AbsTol', 1e-12);
      end
      testCase.verifyEqual(info.loss, norm(info.V(:) - info.Vbar(:)), 'RelTol', 1e-12);
    end

    function testImpulsiveGradientSteps(testCase)
      % A recording close to the start value
      M = 2; L = 1; alpha = 1.7; seed = 1;
      start = zeros(M, M, 2*L+1);
      start(:, :, L+1) = eye(M);
      r = mix(stable(RandStream('mt19937ar', 'Seed', 2), alpha, 2e5 + 2*L + 1, M), ...
        start + 0.1 * randn(M, M, 2*L+1));
      [beta, info] = fit_impulsive_noise(r, L, alpha, seed);
      testCase.assertEqual(info.iterations, 1);

      % The first draw of the fit: 50000 samples from the stream of the seed
      z = stable(RandStream('mt19937ar', 'Seed', seed), alpha, 50000 + 2*L + 1, M);
      loss = @(b) norm(reshape(covariation(mix(z, b), L) - info.Vbar, [], 1));
      % The slope of sqrt(abs(y)) has no bound at zero, so the step of the
      % differences is small
      expected = start;
      for step = 1:3
        expected = expected - 0.01 * finite_differences(loss, expected, 1e-8);
      end
      testCase.verifyEqual(beta / info.scale, expected, 'AbsTol', 1e-6);
    end

    function testFitsGaussianNoise(testCase)
      M = 2; L = 3;
      truth = 0.3 * randn(M, M, L+1);
      truth(:, :, 1) = truth(:, :, 1) + eye(M);
      r = mix(randn(2e5 + L + 1, M), truth);
      [beta, info] = fit_noise(r, L);

      testCase.verifySize(beta, [M M L+1]);
      testCase.verifyEqual(sum(beta.^2, 'all'), M, 'RelTol', 1e-12);
      testCase.verifyLessThan(info.loss, 1e-6 * info.loss0);

      % The model has unit mean power, and the recording does not
      expected = lag_covariance(r, L);
      scale = trace(expected(:, :, 1)) / M;
      testCase.verifyEqual(model_covariance(beta) * scale, expected, 'AbsTol', 1e-6 * scale);
    end

    function testFitsImpulsiveNoise(testCase)
      [r, L, alpha, stream] = impulsive_recording();
      [beta, info] = fit_impulsive_noise(r, L, alpha);

      testCase.verifySize(beta, [2 2 2*L+1]);
      testCase.verifyLessThan(info.loss, 1.5);

      % The loss, as the test computes it for noise that it mixes itself
      z = stable(stream, alpha, 1e6 + 2*L + 1, 2);
      loss = @(b) norm(reshape(covariation(mix(z, b), L) - info.Vbar, [], 1));
      start = zeros(2, 2, 2*L+1);
      start(:, :, L+1) = eye(2);
      testCase.verifyLessThan(loss(beta / info.scale), 1.5);
      testCase.verifyLessThan(loss(beta / info.scale), 0.5 * loss(start));
    end

    function testWarnsAboveThreshold(testCase)
      % Strong mixing over the receivers is far from the start value, and
      % the steps of the fit are too few to reach the threshold
      stream = RandStream('mt19937ar', 'Seed', 2);
      r = stable(stream, 1.7, 1e5, 6) * (eye(6) + 3);
      [beta, info] = testCase.verifyWarning(@() fit_impulsive_noise(r, 2, 1.7), ...
        'fit_impulsive_noise:threshold');
      testCase.verifyGreaterThanOrEqual(info.loss, 1.5);
      testCase.verifyEqual(info.iterations, 10);
      testCase.verifySize(beta, [6 6 5]);
    end

    function testGeneratedNoiseHasInputStatistics(testCase)
      % The use of NoiseModels.jl: fit a model, and generate noise with the
      % statistics of the input
      M = 3; L = 4; T = 4e5;
      truth = 0.3 * randn(M, M, L+1);
      truth(:, :, 1) = truth(:, :, 1) + eye(M);
      r = 2.5 * mix(randn(T + L + 1, M), truth);
      beta = fit_noise(r, L);

      generated = mix(randn(T + L + 1, M), beta);
      testCase.verifyEqual(lag_covariance(generated, L), lag_covariance(r, L) / mean(var(r)), ...
        'AbsTol', 0.02);
    end

    function testFitsOneChannel(testCase)
      L = 6;
      r = filter([1 0.6 -0.3 0.2], 1, randn(2e5, 1));
      beta = fit_noise(r, L);

      testCase.verifySize(beta, [1 1 L+1]);
      testCase.verifyEqual(sum(beta.^2, 'all'), 1, 'RelTol', 1e-12);
      testCase.verifyEqual(model_covariance(beta), lag_covariance(r, L) / var(r), 'AbsTol', 1e-7);
    end

    function testGaussianScaling(testCase)
      M = 4; L = 3;
      truth = 0.3 * randn(M, M, L+1);
      truth(:, :, 1) = truth(:, :, 1) + eye(M);
      r = mix(randn(2e5 + L + 1, M), truth) .* [1 3 0.5 2];
      [beta, info] = fit_noise(r, L);

      power = sum(beta.^2, [2 3]);
      testCase.verifyEqual(sum(power), M, 'RelTol', 1e-12);
      testCase.verifyEqual(power, var(r).' / mean(var(r)), 'RelTol', 1e-6);

      % A recording in another unit: 4 is a power of two, so the result is
      % equal to the last bit
      [beta4, info4] = fit_noise(4 * r, L);
      testCase.verifyEqual(beta4, beta);
      testCase.verifyEqual(info4.s, 4 * info.s);
    end

    function testIterations(testCase)
      [truth, ~, ~, ~, K] = array_model();
      r = mix(randn(5e4 + K, size(truth, 1)), truth);

      [~, few] = fit_noise(r, K-1, 3);
      [beta, many] = fit_noise(r, K-1);
      testCase.verifyEqual(few.iterations, 3);
      testCase.verifyEqual(many.iterations, 100);
      testCase.verifyLessThan(many.loss, few.loss);
      testCase.verifyEqual(fit_noise(r, K-1, 100), beta);
    end

    function testRecoversArrayModel(testCase)
      [truth, Fs, fc, R, K] = array_model();
      M = size(truth, 1);
      r = 3.7 * mix(randn(2e5 + K, M), truth);
      beta = fit_noise(r, K-1);

      % The power of each receiver, and the covariance between the
      % receivers at every lag
      scale = mean(var(r));
      testCase.verifyEqual(sum(beta.^2, [2 3]), var(r).' / scale, 'AbsTol', 5e-3);
      testCase.verifyEqual(model_covariance(beta), lag_covariance(r, K-1) / scale, 'AbsTol', 0.01);

      % The power spectrum of each receiver in the band, against that of
      % the model that made the noise
      nfft = 512;
      f = (0:nfft-1) / nfft * Fs;
      band = abs(f - fc) < 0.4 * R;
      spectrum = @(b) squeeze(sum(abs(fft(b, nfft, 3)).^2, 2));
      difference = 10*log10(spectrum(beta) ./ spectrum(truth));
      testCase.verifyLessThan(max(abs(difference(:, band)), [], 'all'), 0.5);
    end

    function testKeepsDirection(testCase)
      [i, j, k] = ndgrid(1:3, 1:3, 1:4);
      truth = cos(1.3*i + 0.7*j + 0.5*k) ./ k;
      r = mix(randn(4e5 + 4, 3), truth);
      beta = fit_noise(r, 3);

      expected = model_covariance(truth) / (sum(truth.^2, 'all') / 3);
      testCase.verifyEqual(model_covariance(beta), expected, 'AbsTol', 0.01);
      % The check can tell the two apart: the transpose is far from it
      testCase.verifyGreaterThan(max(abs(permute(expected, [2 1 3]) - expected), [], 'all'), 0.2);
    end

    function testImpulsiveScaling(testCase)
      [r, L, alpha, stream] = impulsive_recording();
      beta = fit_impulsive_noise(r, L, alpha);

      power = sum(abs(beta).^alpha, [2 3]).^(2/alpha);
      testCase.verifyEqual(sum(power), 2, 'RelTol', 1e-12);

      % Sources of pseudo-power 1 have the scale 1/sqrt(2).  noisegen draws
      % such sources, and the noise then has the pseudo-powers above.
      w = mix(stable(stream, alpha, 4e5 + 2*L + 1, 2) / sqrt(2), beta);
      measured = [pseudo_power(w(:, 1), alpha); pseudo_power(w(:, 2), alpha)];
      testCase.verifyEqual(measured, power, 'RelTol', 0.02);

      % A recording in another unit
      testCase.verifyEqual(fit_impulsive_noise(4 * r, L, alpha), beta);
    end

    function testImpulsiveSeed(testCase)
      [r, L, alpha] = impulsive_recording();

      beta = fit_impulsive_noise(r, L, alpha);
      testCase.verifyEqual(fit_impulsive_noise(r, L, alpha, 1), beta);
      testCase.verifyNotEqual(fit_impulsive_noise(r, L, alpha, 7), beta);
    end

    function testNoisegenRoundTrip(testCase)
      testCase.assumeEqual(exist('noisegen', 'file'), 2, ...
        'noisegen.m from uwa-channels/matlab is not on the path.');

      % Gaussian noise of an array
      [truth, Fs, fc, R, K] = array_model();
      M = size(truth, 1);
      r = 3.7 * mix(randn(2e5 + K, M), truth);
      noise = struct('alpha', 2, 'beta', fit_noise(r, K-1), 'Fs', Fs, 'fc', fc, 'R', R, 'version', 1);
      expected = lag_covariance(r, K-1) / mean(var(r));

      w = noisegen([4e5, M], Fs, 1:M, noise);
      testCase.verifyEqual(lag_covariance(w, K-1), expected, 'AbsTol', 0.03);
      testCase.verifyEqual(sum(var(w)), M, 'RelTol', 0.01);
      w = noisegen([4e5, 2], Fs, [5 2], noise);
      testCase.verifyEqual(lag_covariance(w, K-1), expected([5 2], [5 2], :), 'AbsTol', 0.03);

      % Impulsive noise
      [r, L, alpha] = impulsive_recording();
      M = 2;
      noise = struct('alpha', alpha, 'beta', fit_impulsive_noise(r, L, alpha), 'Fs', Fs, 'fc', fc, ...
        'R', R, 'version', 1);

      w = noisegen([4e5, M], Fs, 1:M, noise);
      testCase.verifyEqual(pseudo_power(w(:, 1), alpha) + pseudo_power(w(:, 2), alpha), M, 'RelTol', 0.02);
    end

    function testRejectsInvalidInputs(testCase)
      r = randn(100, 2);
      testCase.verifyError(@() fit_noise(r, -1), ?MException);
      testCase.verifyError(@() fit_noise(r, 1.5), ?MException);
      testCase.verifyError(@() fit_noise(r, 4, 0), ?MException);
      testCase.verifyError(@() fit_noise(r(1:5, :), 4), 'fit_noise:samples');
      testCase.verifyError(@() fit_noise([r; NaN NaN], 4), ?MException);
      testCase.verifyError(@() fit_noise(complex(r, r), 4), ?MException);

      testCase.verifyError(@() fit_impulsive_noise(r, -1, 1.7), ?MException);
      testCase.verifyError(@() fit_impulsive_noise(r, 2, 2), ?MException);
      testCase.verifyError(@() fit_impulsive_noise(r, 2, 1.5), ?MException);
      testCase.verifyError(@() fit_impulsive_noise(r, 2, 1.7, -1), ?MException);
      testCase.verifyError(@() fit_impulsive_noise(r(1:5, :), 2, 1.7), 'fit_impulsive_noise:samples');
      testCase.verifyError(@() fit_impulsive_noise([r; Inf 0], 2, 1.7), ?MException);
    end

  end
end


function [unscaled, info] = short_fit()
% A fit of three iterations, which stops far from the minimum.  beta of
% fit_noise is the model at the scale of Rbar with the channel i multiplied
% by kappa * s(i), and its powers sum to M.  unscaled is that model.
M = 4; L = 5;
truth = 0.3 * randn(M, M, L+1);
truth(:, :, 1) = truth(:, :, 1) + eye(M);
r = mix(randn(2e4 + L + 1, M), truth) .* [1 3 0.5 2];
[beta, info] = fit_noise(r, L, 3);
kappa = sqrt(M / sum(info.s.^2 .* diag(info.R(:, :, 1))));
unscaled = beta ./ (kappa * info.s);
end

function g = finite_differences(f, x, h)
% Gradient of the scalar function f at x, from central differences of step h
g = zeros(size(x));
for n = 1:numel(x)
  up = x; up(n) = up(n) + h;
  down = x; down(n) = down(n) - h;
  g(n) = (f(up) - f(down)) / (2*h);
end
end

function x = mix(z, beta)
% The noise of a model from the white noise z, by the definition of the
% model: x(n, i) = sum over j, k of beta(i, j, k) * z(n+k-1, j)
n = size(z, 1) - size(beta, 3);
x = zeros(n, size(beta, 1));
for k = 1:size(beta, 3)
  x = x + z(k:k+n-1, :) * beta(:, :, k).';
end
end

function R = lag_covariance(x, maxlag)
% Covariance of x(n+d, i) and x(n, j) at the lags d = 0 to maxlag
M = size(x, 2);
R = zeros(M, M, maxlag + 1);
for d = 0:maxlag
  c = cov([x(1+d:end, :), x(1:end-d, :)]);
  R(:, :, d+1) = c(1:M, M+1:end);
end
end

function V = covariation(x, maxlag)
% Mean over n of x(n, i) * s(x(n+d, j)), with s(y) = sign(y) * sqrt(abs(y)),
% at the lags d = -maxlag to maxlag
s = sign(x) .* sqrt(abs(x));
T = size(x, 1);
V = zeros(size(x, 2), size(x, 2), 2*maxlag + 1);
for d = -maxlag:maxlag
  n = max(1, 1 - d):min(T, T - d);
  V(:, :, maxlag + 1 + d) = x(n, :).' * s(n + d, :) / numel(n);
end
end

function R = model_covariance(beta)
% Covariance between the channels of the noise of a Gaussian model at the
% lags 0 to maxlag, written as the loops of NoiseModels.jl
[M, ~, K] = size(beta);
R = zeros(M, M, K);
for i = 1:M
  for j = 1:M
    for d = 0:K-1
      R(i, j, d+1) = sum(beta(i, :, 1:end-d) .* beta(j, :, 1+d:end), 'all');
    end
  end
end
end

function z = stable(stream, alpha, n, m)
% Symmetric alpha-stable variates of scale 1 (Chambers, Mallows and Stuck)
v = pi * (rand(stream, n, m) - 0.5);
w = -log(rand(stream, n, m));
z = sin(alpha*v) ./ cos(v).^(1/alpha) .* (cos((1 - alpha)*v) ./ w).^((1 - alpha)/alpha);
end

function [r, L, alpha, stream] = impulsive_recording()
% Alpha-stable noise on two channels, mixed with known coefficients over
% the lags -L to L, and the stream of its random numbers
L = 2;
alpha = 1.7;
stream = RandStream('mt19937ar', 'Seed', 2);
truth = 0.3 * randn(2, 2, 2*L+1);
truth(:, :, L+1) = truth(:, :, L+1) + eye(2);
r = mix(stable(stream, alpha, 2e5 + 2*L + 1, 2), truth);
end

function [beta, Fs, fc, R, K] = array_model()
% Mixing coefficients like those of the noise of an array, as in the tests
% of noisegen in uwa-channels/matlab, with fewer receivers and taps:
% band-pass taps at fc, scaled by 0.5^|i-j| between the receivers i and j,
% with a small random part, and with unequal powers that sum to M.
M = 6;
K = 33;
Fs = 39062.5;
fc = 13000;
R = 4882.8125;

% Impulse response of the ideal band-pass filter, with a Hamming window
n = (-(K-1)/2:(K-1)/2).';
taps = (sin(2*pi*(fc + R/2)/Fs*n) - sin(2*pi*(fc - R/2)/Fs*n)) ./ (pi*n);
taps(n == 0) = 2*R/Fs;
taps = taps .* (0.54 + 0.46*cos(2*pi*n/(K-1)));

beta = zeros(M, M, K);
for i = 1:M
  for j = 1:M
    beta(i, j, :) = 0.5^abs(i-j) * (taps + 0.05 * randn(K, 1));
  end
end
power = 1 + 0.2 * linspace(-1, 1, M).';
beta = beta .* sqrt(power ./ sum(beta.^2, [2 3]));
end

function p = pseudo_power(x, alpha)
% Pseudo-power 2*c^2 of symmetric alpha-stable samples.  The scale c is from
% the moment of order q (Samorodnitsky and Taqqu, 1994):
%   E|X|^q = c^q * 2^q * gamma((q+1)/2) * gamma(1 - q/alpha) / (sqrt(pi) * gamma(1 - q/2)).
% With q = 1/2 the estimate has a finite variance for every alpha above 1.
q = 0.5;
C = 2^q * gamma((q+1)/2) * gamma(1 - q/alpha) / (sqrt(pi) * gamma(1 - q/2));
c = (mean(abs(x).^q) / C)^(1/q);
p = 2 * c^2;
end
