% Channel estimation from a recording of the SFI Smart Ocean dataset.
%
% The SFI Smart Ocean dataset for underwater acoustic communications holds
% hydrophone recordings of probe and communication waveforms, sent in a
% fjord in three frequency bands.  It is open access (CC BY 4.0):
%
%   Data:        https://doi.org/10.21227/3aa6-4k33 (IEEE DataPort)
%   Description: https://doi.org/10.1109/IEEEDATA.2025.3577998
%
% Download the data before you run this script.  IEEE DataPort asks you to
% log in; an IEEE account is free.  This script needs one file:
%
%   LF_R1_cycle01.wav  from RX-LF.zip, the recording of cycle 1 at
%                      receiver 1 in the band from 4 kHz to 8 kHz.
%
% Put the file in the current folder, or change wav_file below.
%
% The signal is the aperiodic probe of the cycle: 72000 bits at 4500 bit/s
% on a carrier of 6 kHz, which is 16 s.  In LF_R1_cycle01.wav it starts 23 s
% into the recording.  The bits are the first 72000 of a maximum-length
% sequence of a shift register with 20 stages.  This script makes them with
% pngen below, so it needs no file of TX-waveforms.zip.  The supplement of
% the description gives the parameters of all waveforms.
%
% The green channel of the library is from the 60 s version of this probe.
% The settings below are those of green, with two changes.  The filter is
% 200 ms long in place of 400 ms: est() discards the time in which the
% filter converges, and a filter of 400 ms takes the whole 16 s.  The gains
% of the PLL are other ones; the comment at these gains says why.
%
% This script demonstrates:
%   1. Reading the recording and generating the bits of the probe.
%   2. Estimating the channel using the est() function.
%   3. Saving the channel in the library format (params, meta).
%   4. Plotting the results using plots().
%
% If you use the data, cite: P. van Walree et al., "SFI Smart Ocean dataset
% for underwater acoustic communications," IEEE DataPort, 2025,
% doi: 10.21227/3aa6-4k33.
%
% Author: Zhengnan Li, Claude (Fable 5.2)
% Email : uwa-channels@ofdm.link
%
% License: MIT
%
% Revision history:
%   - Dec. 10, 2026: Initial release.
%   - Dec. 12, 2026: Renamed from example_sfi_smart_ocean.m.
%

%% Clean
clear;
clc;
close all;

%% File of the dataset
wav_file = 'LF_R1_cycle01.wav';   % From RX-LF.zip
assert(isfile(wav_file), ['%s is not here.  Download RX-LF.zip from ', ...
  'https://doi.org/10.21227/3aa6-4k33 and put the file in the current ', ...
  'folder.'], wav_file);

%% Parameters of the probe
fc = 6e3;             % Center frequency [Hz]
R = 4500;             % Bit rate [bit/s]
T = 16;               % Duration of the probe [s]
t_probe = [21, 41];   % Part of the recording that holds the probe [s]

%% Read the recording and generate the bits
info = audioinfo(wav_file);
Fs = info.SampleRate;
received = audioread(wav_file, round(t_probe * Fs));

d = pngen(T * R).' * 2 - 1;

%% Estimation input
data.Fs = Fs;
data.R = R;
data.fc = fc;
data.d = d;
data.r = received;

%% Channel estimation parameters
param = struct;
param.nsd = 2;                  % Samples per symbol in delay domain
param.nslr = 2;                 % Delay tracking rate: Tr = Ts / nslr
param.nst = 1 / 100;            % Samples per symbol in time domain
param.M = size(data.r, 2);
param.N = 1;                    % The probe does not repeat
param.K_1 = 10;                 % Anti-causal symbols (excluding 0 delay)
param.K_2 = ceil(0.2 * R) - param.K_1;  % Causal symbols (including 0 delay)
param.delta = 0;                % Synchronization fine adjustment [samples]
param.Fs = data.Fs;
param.R = data.R;
param.fc = data.fc;
param.element_spacing = 0;      % One hydrophone
param.vertical = false;
param.sync_length = 16384;
param.limit = -30;

param.optim = 1;                % 1: LMS
param.mu = 0.25 / (param.K_1 + param.K_2) / param.nsd;

% The fjord reverberates for seconds, so part of the signal arrives after
% the end of the filter and reaches the PLL as noise.  The gains of the PLL
% are low for that reason.  With the gains of green, 1e-5 and 1e-6, the
% phase swings at the natural frequency of the loop.  These gains give the
% same error without the swing.
param.Kf_1 = 1e-3;
param.Kf_2 = 1e-7;
param.delay_tracking = true;

%% Estimate
tic
[h_hat, theta_hat] = est(data, param);
toc

%% Build output structs
params = struct;
params.fs_delay = param.R * param.nsd;
params.fs_time = param.R * param.nst;
params.fc = param.fc;

meta = struct;
meta.description = sprintf(['SFI Smart Ocean dataset, %s; aperiodic PRBS; ', ...
  'fc=%.0fkHz'], wav_file, fc/1e3);
meta.nsd = param.nsd;
meta.nst = param.nst;
meta.Fs = param.Fs;
meta.K_1 = param.K_1;
meta.K_2 = param.K_2;
meta.fc = param.fc;
meta.element_spacing = param.element_spacing;
meta.vertical = param.vertical;
meta.delay_tracking = param.delay_tracking;
meta.limit = param.limit;
meta.optim = param.optim;
meta.mu = param.mu;
meta.Kf_1 = param.Kf_1;
meta.Kf_2 = param.Kf_2;
if param.delay_tracking
  meta.nslr = param.nslr;
end
meta.codename = 'sfi_example';

%% Save
save_path = 'sfi_example';
version = 1.0;
if param.delay_tracking
  phi_hat = theta_hat;
  save(save_path + ".mat", "h_hat", "phi_hat", "params", "meta", "version", ...
    "-v7.3", "-nocompression");
else
  save(save_path + ".mat", "h_hat", "theta_hat", "params", "meta", "version", ...
    "-v7.3", "-nocompression");
end
fprintf('Saved to %s.mat\n', save_path);

%% Plot
figs = plots(h_hat, theta_hat, params, meta);
exportgraphics(figs.main, save_path + ".pdf", "Resolution", 300);
fprintf('Figure saved to %s.pdf\n', save_path);

%% Subfunctions
function b = pngen(N)
% The first N bits of the maximum-length sequence of the probe, as a row of
% zeros and ones.  The sequence is that of a linear feedback shift register
% with 20 stages: the first 20 bits are 19 zeros and a one, and each later
% bit is the sum modulo 2 of the bits 20, 9, 5 and 1 places before it.
b = zeros(1, N);
b(20) = 1;
for i = 21:N
  b(i) = mod(b(i-20) + b(i-9) + b(i-5) + b(i-1), 2);
end
end

% [EOF]
