classdef testNoise < matlab.unittest.TestCase
  % TESTNOISE Unit tests for the noise fits
  %
  % Each test makes its own noise.  None needs a recording.
  %
  %   testLagCovariance:   lag_covariance equals cov of the two slices.
  %   testLossIsItsDefinition: noise_loss equals the sums of its
  %                        definition, written as loops.
  %   testLossGradient, testImpulsiveLossGradient: the gradients of
  %                        noise_loss and impulsive_loss equal finite
  %                        differences.
  %   testFitsGaussianNoise: fit_noise, on Gaussian noise mixed with known
  %                        coefficients, gives a model with the lag
  %                        covariance of that noise and with
  %                        sum(beta.^2) = M.
  %   testFitsImpulsiveNoise: fit_impulsive_noise, on alpha-stable noise
  %                        mixed with known coefficients, reaches its
  %                        threshold; the loss on a new draw is less than
  %                        half of that of the start value; and the
  %                        generated noise has the median absolute value of
  %                        the white noise.
  %
  % Other m-files required: fit_noise.m, noise_loss.m, lag_covariance.m,
  %                         fit_impulsive_noise.m, impulsive_loss.m,
  %                         covariation.m, mix_noise.m
  % Subfunctions: finite_differences, stable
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
      testCase.verifyEqual(mean(median(abs(mix_noise(z, beta)), 1)), median(abs(z(:))), 'RelTol', 0.02);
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
