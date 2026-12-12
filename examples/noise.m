% Demonstration of the fits of the noise models.
%
% This script demonstrates:
%   1. Generating synthetic Gaussian and impulsive noise on an array.
%   2. Fitting the mixing coefficients with fit_noise() and
%      fit_impulsive_noise().
%   3. Saving the models in the library format (alpha, beta, Fs, fc, R).
%   4. Comparing the statistics of the models with those of the input.
%
% With data from the sea, a noise recording takes the place of the synthetic
% noise: num_samples-by-M, without signal, filtered to the band of interest,
% and at the sampling rate Fs of the model.
%
% noisegen of uwa-channels/matlab generates noise from a saved model:
%
%   model = load('synthetic_noise.mat');
%   w = noisegen([num_samples, M], fs, 1:M, model);
%
% Author: Zhengnan Li, Claude (Fable 5.2)
% Email : uwa-channels@ofdm.link
%
% License: MIT
%
% Revision history:
%   - Dec.  6, 2026: Initial release.
%   - Dec. 12, 2026: Renamed from example_noise.m.  The struct of a model
%                    is named model, because a variable noise would
%                    hide this script.
%

%% Clean
clear;
clc;
close all;

%% Parameters
Fs = 16e3;            % Sampling rate of the noise models
fc = 10e3;            % Center frequency
R = 8e3;              % Signal bandwidth
M = 4;                % Number of receivers
num_samples = 2e5;    % Length of the noise

%% Gaussian noise
% White Gaussian noise, colored in time with a filter and mixed over the
% receivers: neighbors are more alike than receivers far apart.
maxlag = 8;
taps = [1 0.6 -0.3 0.2];
mixing = 0.5.^abs((1:M) - (1:M).');
r = filter(taps, 1, randn(num_samples, M)) * mixing;

tic
[beta, info] = fit_noise(r, maxlag);
toc
fprintf('Gaussian fit: loss %.2g at the start, %.2g after %d iterations\n', ...
  info.loss0, info.loss, info.iterations);

model = struct('alpha', 2, 'beta', beta, 'Fs', Fs, 'fc', fc, 'R', R, 'version', 1);
save('synthetic_noise.mat', '-struct', 'model', '-v7.3', '-nocompression');
fprintf('Saved to synthetic_noise.mat\n');

% The covariance between the receivers at the lags 0 to maxlag, of the
% input and of the model, with every receiver of the input at unit power.
C_input = info.Rbar;
C_model = info.R;

%% Impulsive noise
% White symmetric alpha-stable noise, colored and mixed in the same way.
% The fit takes alpha as known.
alpha = 1.7;
maxlag_impulsive = 2;
r = filter([0.4 1 0.4], 1, stable(alpha, num_samples, M)) * mixing;

tic
[beta, info] = fit_impulsive_noise(r, maxlag_impulsive, alpha);
toc
fprintf('Impulsive fit: loss %.2g after %d training draws\n', info.loss, info.iterations);

model = struct('alpha', alpha, 'beta', beta, 'Fs', Fs, 'fc', fc, 'R', R, 'version', 1);
save('synthetic_impulsive_noise.mat', '-struct', 'model', '-v7.3', '-nocompression');
fprintf('Saved to synthetic_impulsive_noise.mat\n');

% This noise has no covariance.  The fit matches the covariation at the lags
% -maxlag_impulsive to maxlag_impulsive, with the input at unit scale.
V_input = info.Vbar;
V_model = info.V;

%% Plot the statistics between receiver 1 and every receiver
figure;
subplot(2, 1, 1);
plot(0:maxlag, squeeze(C_input(1, :, :)).', '-');
hold on;
set(gca, 'ColorOrderIndex', 1);
plot(0:maxlag, squeeze(C_model(1, :, :)).', 'o');
grid on;
xlabel('Lag [samples]');
ylabel('Covariance');
title('Gaussian noise: input (lines) and model (circles)');
legend(compose('Receivers 1 and %d', 1:M), 'Location', 'best');

subplot(2, 1, 2);
plot(-maxlag_impulsive:maxlag_impulsive, squeeze(V_input(1, :, :)).', '-');
hold on;
set(gca, 'ColorOrderIndex', 1);
plot(-maxlag_impulsive:maxlag_impulsive, squeeze(V_model(1, :, :)).', 'o');
grid on;
xlabel('Lag [samples]');
ylabel('Covariation');
title(sprintf('Impulsive noise, \\alpha = %.1f: input (lines) and model (circles)', alpha));

exportgraphics(gcf, 'synthetic_noise.pdf', 'Resolution', 300);
fprintf('Figure saved to synthetic_noise.pdf\n');

%% Subfunctions
function z = stable(alpha, n, m)
% Symmetric alpha-stable variates of scale 1 (Chambers, Mallows and Stuck)
v = pi * (rand(n, m) - 0.5);
w = -log(rand(n, m));
z = sin(alpha*v) ./ cos(v).^(1/alpha) .* (cos((1 - alpha)*v) ./ w).^((1 - alpha)/alpha);
end

% [EOF]
