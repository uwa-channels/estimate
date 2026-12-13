% Channel estimation from a recording of the Heard Island Feasibility Test.
%
% In the Heard Island Feasibility Test (HIFT) of January 1991, a ship near
% Heard Island, in the southern Indian Ocean, sent coded signals at 57 Hz,
% and stations in all oceans recorded them.  The University of Michigan HIFT
% Group put the recordings on six CDs, free for study:
%
%   Data:        https://staff.washington.edu/dushaw/heard/data/index.shtml
%   Description: "The HIFT Data Set", hiftdata.pdf on CD 1
%
% Download the data before you run this script.  This script needs one file:
%
%   X0270949.SAM  from folder X of CD 6 (CD 1 has it too, in 0CODE/MATLAB),
%                 the recording of one hydrophone at Christmas Island,
%                 5500 km from the source, which starts at 09:49:56 on
%                 27 January 1991 and lasts 83 minutes.
%
% Put the file in the current folder, or change sam_file below.
%
% The signal is the transmission M2 of that day, one hour long.  It starts
% 12 minutes into the recording.  A maximum-length sequence of 511 digits
% modulates the phase of the carrier by +45 or -45 degrees.  A digit lasts
% 5 cycles of the carrier, which is 11.4 digits per second, so the sequence
% repeats every 44.8 s, 80 times in the hour.  This script makes the digits
% with pngen below.
%
% The test had four such signals, M1 to M4, with sequences of 255, 511,
% 1023 and 2047 digits.  For another recording, set sam_file, channel,
% signal and v below.  README.md lists the recordings that give an estimate
% with this script, each with its signal and its speed.  Section 6 of the
% description gives the signal and the speed of every recording.
%
% Before the estimate, this script keeps the band of the signal, removes the
% Doppler of the moving ship by resampling, with the speed that the
% description gives, removes the carrier, and drops the part of the
% recording before the signal.  The comments at these steps say why.
%
% No channel of the library is from this test.  The settings below follow
% those of the library: RLS that remembers two filter lengths, and a PLL
% with a damping of 1/sqrt(2).  At Christmas Island the arrivals spread
% over 8 s and the strongest one is the last, so most of the filter is
% before it.
%
% This script demonstrates:
%   1. Reading the recording and generating the digits of the sequence.
%   2. Estimating the channel using the est() function.
%   3. Saving the channel in the library format (params, meta).
%   4. Plotting the results using plots().
%
% If you use the data, cite the paper that fits your work from the issue of
% J. Acoust. Soc. Am. on the test, vol. 96, no. 4, October 1994, for example
% W. H. Munk, R. C. Spindel, A. Baggeroer, and T. G. Birdsall, "The Heard
% Island Feasibility Test," pp. 2330-2342.
%
% Author: Zhengnan Li, Claude (Fable 5.2)
% Email : uwa-channels@ofdm.link
%
% License: MIT
%
% Revision history:
%   - Dec. 12, 2026: Initial release, then renamed from
%                    example_heard_island.m.
%   - Dec. 13, 2026: Subtract the carrier, measured over 255 digits.  The
%                    sum over 8 samples that removed it before left the
%                    middle of the band 23 dB down.  Add the settings
%                    channel, signal and v for the other recordings of the
%                    test, and start the recording where the carrier starts.
%

%% Clean
clear;
clc;
close all;

%% Recording and its signal
sam_file = 'X0270949.SAM';        % From folder X of CD 6
channel = 1;                      % Hydrophone of the file
signal = 'M2';                    % Signal of the transmission: M1, M2, M3 or M4
v = -1.798;                       % Speed of the ship toward the hydrophone [m/s]
assert(isfile(sam_file), ['%s is not here.  Download it from ', ...
  'https://staff.washington.edu/dushaw/heard/data/index.shtml and put ', ...
  'the file in the current folder.'], sam_file);

%% Parameters of the signal
Fs = 228;             % Sampling rate of the recording [Hz]
fc = 57;              % Carrier frequency [Hz]
R = fc / 5;           % Digit rate: a digit is 5 cycles of the carrier [digits/s]
c = 1498;             % Speed of sound that goes with v [m/s]

% Law of the sequence of each signal, in octal
laws = struct('M1', '537', 'M2', '1473', 'M3', '2033', 'M4', '5747');

%% Read the recording and generate the digits
received = read_sam(sam_file);
received = received(:, channel);

% Keep the band of the signal
received = bandpass(received, [fc - R/2, fc + R/2], Fs, 'Steepness', 0.9);

% A ship that moves away from the hydrophone stretches the signal, and one
% that moves toward it compresses the signal.  The description gives the
% speed v, estimated from the frequency of the carrier.  Resampling by p/q
% undoes the stretch, so the estimate needs no delay tracking.
[p, q] = rat(1 / (1 - v/c));
received = resample(received, p, q);

d = pngen(laws.(signal)).' * 2 - 1;

% At +45 and -45 degrees of phase, half of the power is a carrier without
% modulation, which a sequence of +1 and -1 does not have.  The mean of the
% recording at baseband over 255 digits, 22 s, is that carrier.
% Subtracting it takes a line 0.04 Hz wide from the band.  A longer mean
% does not follow the phase of the carrier: with a mean over one period of
% M3, 90 s, the error of the estimate from X0260954.SAM was 0.95 of the
% power, against 0.81.  Do not remove the carrier with a sum over its
% cycles: the response of such a sum is zero at the carrier and rises with
% the distance from it, so the estimate loses the middle of the band.
lo = exp(-2j * pi * fc / Fs * (0:size(received, 1) - 1).');
carrier = movmean(received .* lo, round(255 * Fs / R));
received = received - 2 * real(carrier .* conj(lo));

% est synchronizes on the first peak of its correlation, and a peak of the
% noise before the signal misleads it.  The signal is there when the
% carrier is, so start the recording where the carrier rises above 0.3 of
% its level, and count the periods of the sequence until it falls for the
% last time.  The synchronization can take up to one period.
level = sort(abs(carrier));
on = find(abs(carrier) > 0.3 * level(round(0.9 * end)));
received = received(on(1):end);
periods = floor((on(end) - on(1)) * R / Fs / numel(d)) - 1;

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
param.N = periods;              % Periods of the sequence in the signal
param.K_1 = 250;                % Anti-causal symbols (excluding 0 delay)
param.K_2 = 100;                % Causal symbols (including 0 delay)
if numel(d) < 350               % M1: the filter is shorter than one period
  param.K_1 = 180;
  param.K_2 = 70;
end
param.delta = 0;                % Synchronization fine adjustment [samples]
param.Fs = data.Fs;
param.R = data.R;
param.fc = data.fc;
param.element_spacing = 0;      % One hydrophone
param.vertical = false;
param.sync_length = numel(d);   % One period
param.limit = -30;

% RLS remembers 1 / (1 - lambda) samples: two filter lengths here
param.optim = 2;                % 2: RLS
param.lambda = 1 - 1 / (2 * (param.K_1 + param.K_2) * param.nsd);
param.regularization = 1e-3;

% Kf_2 sets the natural frequency of the PLL, sqrt(Kf_2) rad per sample for
% one hydrophone.  With Kf_1 = sqrt(2 * Kf_2) its damping is 1/sqrt(2), and
% the phase does not swing at that frequency.
param.Kf_2 = 1e-5;
param.Kf_1 = sqrt(2 * param.Kf_2);
param.delay_tracking = false;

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
meta.description = sprintf(['Heard Island Feasibility Test, %s, channel ', ...
  '%d; sequence %s; fc=%.0fHz'], sam_file, channel, signal, fc);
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
meta.lambda = param.lambda;
meta.regularization = param.regularization;
meta.Kf_1 = param.Kf_1;
meta.Kf_2 = param.Kf_2;
if param.delay_tracking
  meta.nslr = param.nslr;
end
meta.codename = 'heard_island_example';

%% Save
% The recording was resampled by p/q before the estimate.  f_resamp is the
% inverse of that: with it, replay of uwa-channels/matlab and
% uwa-channels/python puts the Doppler of the ship back.
f_resamp = q / p;
save_path = 'heard_island_example';
version = 1.0;
if param.delay_tracking
  phi_hat = theta_hat;
  save(save_path + ".mat", "h_hat", "phi_hat", "f_resamp", "params", "meta", ...
    "version", "-v7.3", "-nocompression");
else
  save(save_path + ".mat", "h_hat", "theta_hat", "f_resamp", "params", "meta", ...
    "version", "-v7.3", "-nocompression");
end
fprintf('Saved to %s.mat\n', save_path);

%% Plot
figs = plots(h_hat, theta_hat, params, meta);
exportgraphics(figs.main, save_path + ".pdf", "Resolution", 300);
fprintf('Figure saved to %s.pdf\n', save_path);

%% Subfunctions
function x = read_sam(file)
% The samples of a file of the HIFT data set, one column for each channel.
% The file is a header of text that ends with the line *DATA*, then the
% samples as 16-bit integers, low byte first, one for each channel in turn.
% The header has a line with "channel:" for each channel.
fid = fopen(file, 'r', 'ieee-le');
assert(fid > 0, 'Cannot open %s.', file);
closer = onCleanup(@() fclose(fid));
channels = 0;
line = fgetl(fid);
while ischar(line) && ~strcmp(strtrim(line), '*DATA*')
  channels = channels + contains(line, 'channel:');
  line = fgetl(fid);
end
assert(ischar(line) && channels > 0, '%s is not a file of the HIFT data set.', file);
x = fread(fid, [channels, Inf], 'int16').';
end

function b = pngen(law)
% One period of the maximum-length sequence with the law LAW, as a row of
% zeros and ones.  The description writes the law of a linear feedback
% shift register with n stages in octal.  A one at bit k of the law, below
% bit n, is a tap n - k places back: the first n digits are n - 1 zeros and
% a one, and each later digit is the sum modulo 2 of the digits at the
% taps.  For the law 1473 of M2, n is 9 and the taps are 9, 8, 6, 5, 4 and 1
% places back.  seq.m of the data set gives the same digits.
bits = find(fliplr(dec2bin(base2dec(law, 8))) == '1') - 1;
n = bits(end);
taps = n - bits(1:end-1);
b = zeros(1, 2^n - 1);
b(n) = 1;
for i = n + 1 : numel(b)
  b(i) = mod(sum(b(i - taps)), 2);
end
end

% [EOF]
