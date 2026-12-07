classdef testNoise < matlab.unittest.TestCase
  % TESTNOISE Unit tests for the noise fits
  %
  % Each test makes its own noise.  None needs a recording.
  %
  % The functions against their definitions:
  %   testLagCovariance:   lag_covariance equals cov of the two slices.
  %   testLossIsItsDefinition: noise_loss equals the sums of its
  %                        definition, written as the loops of
  %                        NoiseModels.jl.
  %   testMixNoiseIsItsDefinition: mix_noise equals the loops of rand of
  %                        NoiseModels.jl.
  %   testCovariationIsItsDefinition: covariation equals its definition,
  %                        written as a loop, at a negative, a zero and a
  %                        positive lag.
  %   testLossGradient, testImpulsiveLossGradient: the gradients of
  %                        noise_loss and impulsive_loss equal finite
  %                        differences.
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
  %                        threshold, and the loss on a new draw is less
  %                        than half of that of the start value.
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
  % Other m-files required: fit_noise.m, noise_loss.m, lag_covariance.m,
  %                         fit_impulsive_noise.m, impulsive_loss.m,
  %                         covariation.m, mix_noise.m
  %                         noisegen.m from uwa-channels/matlab (one test)
  % Subfunctions: finite_differences, stable, array_model,
  %               model_covariance, pseudo_power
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
      x = randn(500, 3);
      R = lag_covariance(x, 4);
      testCase.verifySize(R, [3 3 5]);
      for d = [0 4]
        c = cov(x(1+d:end, 2), x(1:end-d, 3));
        testCase.verifyEqual(R(2, 3, d+1), c(1, 2), 'AbsTol', 1e-12);
      end
    end

    function testLossIsItsDefinition(testCase)
      M = 4; L = 5;
      beta = randn(M, M, L+1);
      Rbar = randn(M, M, L+1);
      [f, ~, R] = noise_loss(beta, Rbar);

      R_loops = zeros(M, M, L+1);
      for i = 1:M
        for j = 1:M
          for d = 0:L
            R_loops(i, j, d+1) = sum(beta(i, :, 1:end-d) .* beta(j, :, 1+d:end), 'all');
          end
        end
      end
      testCase.verifyEqual(R, R_loops, 'AbsTol', 1e-12);
      testCase.verifyEqual(f, sum((Rbar - R_loops).^2, 'all'), 'RelTol', 1e-12);
    end

    function testLossGradient(testCase)
      beta = randn(4, 4, 6);
      Rbar = randn(4, 4, 6);
      [~, g] = noise_loss(beta, Rbar);
      expected = finite_differences(@(b) noise_loss(b, Rbar), beta);
      testCase.verifyEqual(g, expected, 'AbsTol', 1e-6 * max(abs(g), [], 'all'));
    end

    function testImpulsiveLossGradient(testCase)
      M = 2; L = 2;
      beta = 0.3 * randn(M, M, 2*L+1);
      beta(:, :, L+1) = beta(:, :, L+1) + eye(M);
      z = stable(RandStream('mt19937ar', 'Seed', 1), 1.7, 300 + 2*L + 1, M);
      Vbar = 0.2 * randn(M, M, 2*L+1);
      [~, g] = impulsive_loss(beta, z, Vbar);
      expected = finite_differences(@(b) impulsive_loss(b, z, Vbar), beta);
      testCase.verifyEqual(g, expected, 'AbsTol', 1e-6 * max(abs(g), [], 'all'));
    end

    function testFitsGaussianNoise(testCase)
      M = 2; L = 3;
      truth = 0.3 * randn(M, M, L+1);
      truth(:, :, 1) = truth(:, :, 1) + eye(M);
      r = mix_noise(randn(2e5 + L + 1, M), truth);
      [beta, info] = fit_noise(r, L);

      testCase.verifySize(beta, [M M L+1]);
      testCase.verifyEqual(sum(beta.^2, 'all'), M, 'RelTol', 1e-12);
      testCase.verifyLessThan(info.loss, 1e-6 * info.loss0);

      % The model has unit mean power, and the recording does not
      [~, ~, R] = noise_loss(beta, zeros(size(beta)));
      expected = lag_covariance(r, L);
      scale = trace(expected(:, :, 1)) / M;
      testCase.verifyEqual(R * scale, expected, 'AbsTol', 1e-6 * scale);
    end

    function testFitsImpulsiveNoise(testCase)
      M = 2; L = 2; alpha = 1.7;
      stream = RandStream('mt19937ar', 'Seed', 2);
      truth = 0.3 * randn(M, M, 2*L+1);
      truth(:, :, L+1) = truth(:, :, L+1) + eye(M);
      r = mix_noise(stable(stream, alpha, 2e5 + 2*L + 1, M), truth);
      [beta, info] = fit_impulsive_noise(r, L, alpha);

      testCase.verifySize(beta, [M M 2*L+1]);
      testCase.verifyLessThan(info.loss, 1.5);

      z = stable(stream, alpha, 2e5 + 2*L + 1, M);
      start = zeros(M, M, 2*L+1);
      start(:, :, L+1) = eye(M);
      testCase.verifyLessThan(impulsive_loss(beta / info.scale, z, info.Vbar), ...
        0.5 * impulsive_loss(start, z, info.Vbar));
    end

    function testMixNoiseIsItsDefinition(testCase)
      % The loops of rand of NoiseModels.jl
      M = 3; K = 4; n = 20;
      beta = randn(M, M, K);
      z = randn(n + K, M);
      expected = zeros(n, M);
      for i = 1:M
        for k = 1:n
          expected(k, i) = sum(squeeze(beta(i, :, :)) .* z(k:k+K-1, :).', 'all');
        end
      end
      testCase.verifyEqual(mix_noise(z, beta), expected, 'AbsTol', 1e-12);
    end

    function testCovariationIsItsDefinition(testCase)
      T = 200; L = 2;
      x = randn(T, 3);
      V = covariation(x, L);
      testCase.verifySize(V, [3 3 2*L+1]);
      for d = [-2 0 1]
        total = 0;
        count = 0;
        for n = 1:T
          if n + d >= 1 && n + d <= T
            total = total + x(n, 2) * sign(x(n+d, 3)) * sqrt(abs(x(n+d, 3)));
            count = count + 1;
          end
        end
        testCase.verifyEqual(V(2, 3, L+1+d), total / count, 'AbsTol', 1e-12);
      end
    end

    function testGeneratedNoiseHasInputStatistics(testCase)
      % The use of NoiseModels.jl: fit a model, and generate noise with the
      % statistics of the input
      M = 3; L = 4; T = 4e5;
      truth = 0.3 * randn(M, M, L+1);
      truth(:, :, 1) = truth(:, :, 1) + eye(M);
      r = 2.5 * mix_noise(randn(T + L + 1, M), truth);
      beta = fit_noise(r, L);

      generated = mix_noise(randn(T + L + 1, M), beta);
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
      r = mix_noise(randn(2e5 + L + 1, M), truth) .* [1 3 0.5 2];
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
      r = mix_noise(randn(5e4 + K, size(truth, 1)), truth);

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
      r = 3.7 * mix_noise(randn(2e5 + K, M), truth);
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
      r = mix_noise(randn(4e5 + 4, 3), truth);
      beta = fit_noise(r, 3);

      expected = model_covariance(truth) / (sum(truth.^2, 'all') / 3);
      testCase.verifyEqual(model_covariance(beta), expected, 'AbsTol', 0.01);
      % The check can tell the two apart: the transpose is far from it
      testCase.verifyGreaterThan(max(abs(permute(expected, [2 1 3]) - expected), [], 'all'), 0.2);
    end

    function testImpulsiveScaling(testCase)
      M = 2; L = 2; alpha = 1.7;
      stream = RandStream('mt19937ar', 'Seed', 2);
      truth = 0.3 * randn(M, M, 2*L+1);
      truth(:, :, L+1) = truth(:, :, L+1) + eye(M);
      r = mix_noise(stable(stream, alpha, 2e5 + 2*L + 1, M), truth);
      beta = fit_impulsive_noise(r, L, alpha);

      power = sum(abs(beta).^alpha, [2 3]).^(2/alpha);
      testCase.verifyEqual(sum(power), M, 'RelTol', 1e-12);

      % Sources of pseudo-power 1 have the scale 1/sqrt(2).  noisegen draws
      % such sources, and the noise then has the pseudo-powers above.
      w = mix_noise(stable(stream, alpha, 4e5 + 2*L + 1, M) / sqrt(2), beta);
      measured = [pseudo_power(w(:, 1), alpha); pseudo_power(w(:, 2), alpha)];
      testCase.verifyEqual(measured, power, 'RelTol', 0.02);

      % A recording in another unit
      testCase.verifyEqual(fit_impulsive_noise(4 * r, L, alpha), beta);
    end

    function testImpulsiveSeed(testCase)
      M = 2; L = 2; alpha = 1.7;
      stream = RandStream('mt19937ar', 'Seed', 2);
      truth = 0.3 * randn(M, M, 2*L+1);
      truth(:, :, L+1) = truth(:, :, L+1) + eye(M);
      r = mix_noise(stable(stream, alpha, 2e5 + 2*L + 1, M), truth);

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
      r = 3.7 * mix_noise(randn(2e5 + K, M), truth);
      noise = struct('alpha', 2, 'beta', fit_noise(r, K-1), 'Fs', Fs, 'fc', fc, 'R', R, 'version', 1);
      expected = lag_covariance(r, K-1) / mean(var(r));

      w = noisegen([4e5, M], Fs, 1:M, noise);
      testCase.verifyEqual(lag_covariance(w, K-1), expected, 'AbsTol', 0.03);
      testCase.verifyEqual(sum(var(w)), M, 'RelTol', 0.01);
      w = noisegen([4e5, 2], Fs, [5 2], noise);
      testCase.verifyEqual(lag_covariance(w, K-1), expected([5 2], [5 2], :), 'AbsTol', 0.03);

      % Impulsive noise
      M = 2; L = 2; alpha = 1.7;
      stream = RandStream('mt19937ar', 'Seed', 2);
      truth = 0.3 * randn(M, M, 2*L+1);
      truth(:, :, L+1) = truth(:, :, L+1) + eye(M);
      r = mix_noise(stable(stream, alpha, 2e5 + 2*L + 1, M), truth);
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


function g = finite_differences(f, x)
% Gradient of the scalar function f at x, from central differences
g = zeros(size(x));
h = 1e-6;
for n = 1:numel(x)
  up = x; up(n) = up(n) + h;
  down = x; down(n) = down(n) - h;
  g(n) = (f(up) - f(down)) / (2*h);
end
end


function z = stable(stream, alpha, n, m)
% Symmetric alpha-stable variates of scale 1 (Chambers, Mallows and Stuck)
v = pi * (rand(stream, n, m) - 0.5);
w = -log(rand(stream, n, m));
z = sin(alpha*v) ./ cos(v).^(1/alpha) .* (cos((1 - alpha)*v) ./ w).^((1 - alpha)/alpha);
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

function R = model_covariance(beta)
% Covariance between the channels of the noise of a Gaussian model at the
% lags 0 to maxlag
[~, ~, R] = noise_loss(beta, zeros(size(beta)));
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
