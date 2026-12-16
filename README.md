# Underwater Acoustic Channel Toolbox — Channel and Noise Estimation Scripts

[![Generic badge](https://img.shields.io/badge/MATLAB-R2021a-BLUE.svg)](https://shields.io/) with [Signal Processing Toolbox™](https://www.mathworks.com/products/signal.html).

This MATLAB® toolbox estimates underwater acoustic channels from single-carrier recordings and visualizes the results.  It also fits the noise models of the library to noise recordings; that part needs no toolbox.

Please report bugs and suggest enhancements by [creating a new issue](https://github.com/uwa-channels/estimate/issues). We welcome your feedback.

## Quick start

Clone the repository, and then, from its root folder in MATLAB, run:

```matlab
install
estimate
```

`install` adds `src` and `examples` to the search path and saves the path, so you only need to run it once.  The script `estimate`, in `examples`, generates a BPSK signal, passes it through a synthetic multipath channel with Doppler, estimates the time-varying impulse response, saves it in the library format, and plots the results.  `noise` does the same for the noise models: it makes Gaussian and impulsive noise that is colored in time and over the receivers, fits the two models, saves them in the library format, and plots the statistics of the input and of the models.  Two more examples estimate a channel from a recording made at sea; the next section shows them.

## Examples with data from the sea

Two examples take you from a raw recording to a channel of the library.  Each one reads the recording, generates the sequence that was sent, estimates the channel, saves it in the library format, and plots it.  The data are public.  You download one file for each example, put it in the current folder, and run the script; the top of each script says where the file is.  The pictures below are the summary figures that the two scripts make with `plots`.

### `sfi_smart_ocean`: a fjord at 6 kHz

The open-access [SFI Smart Ocean dataset](https://doi.org/10.21227/3aa6-4k33) holds hydrophone recordings of probe and communication waveforms, sent in a fjord.  The example needs one file of it, `LF_R1_cycle01.wav`.  It estimates the channel from the aperiodic probe of that recording: 72000 bits at 4500 bit/s on a carrier of 6 kHz, 16 s long.  The green channel of the library is from the same experiment.

![Summary figure of the channel that sfi_smart_ocean estimates: impulse response against time, Doppler-delay function, multipath intensity profile, and phase of the PLL](figures/sfi_smart_ocean.png)

The estimate covers 200 ms of delay and 12 s of time.  Two arrivals of almost the same power come first, 4 ms apart, and a group of arrivals follows at 43 ms, 13 dB below the strongest one.  The arrivals keep their delays for the whole estimate, so the Doppler-delay function is a narrow line.

### `heard_island`: 5500 km at 57 Hz

In the [Heard Island Feasibility Test](https://staff.washington.edu/dushaw/heard/data/index.shtml) of 1991, a ship near Heard Island, in the southern Indian Ocean, sent coded signals at 57 Hz, and stations in all oceans recorded them.  The example needs one file of the test, `X0270949.SAM`: the signal M2, one hour long, at a hydrophone at Christmas Island, 5500 km from the source.  Before the estimate, the script keeps the band of the signal, removes the Doppler of the moving ship by resampling, and removes the carrier.  No channel of the library is from this test.

![Summary figure of the channel that heard_island estimates: impulse response against time, Doppler-delay function, multipath intensity profile, and phase of the PLL](figures/heard_island.png)

The estimate covers 31 s of delay and 55 minutes of time.  The arrivals within 10 dB of the strongest one spread over 6 s, and the strongest one is near the end of them.  The phase of the PLL wanders over 12 rad in the hour.

The test had four signals with a sequence, M1 to M4, and receivers in all oceans.  The script gives an estimate from each recording of this table, at receivers from 21 km to 9192 km from the source.  For a row, set `sam_file`, `channel`, `signal` and `v` at the top of the script.

| Receiver | Distance | File | Signal | `v` [m/s] | Channels | Peak [dB] | Time [min] |
|---|---|---|---|---|---|---|---|
| Heard Island | 21 km | `H0291748.SAM` | M1 | -1.444 | 1 | 22 | 22 |
| Heard Island | 21 km | `H0300848.SAM` | M2 | -1.440 | 1 | 18 | 21 |
| Kerguelen Island | 508 km | `K0302055.SAM` | M3 | -0.706 | 1 | 14 | 57 |
| Christmas Island | 5496 km | `X0260954.SAM` | M3 | -0.378 | 1 | 16 | 52 |
| Christmas Island | 5496 km | `X0261849.SAM` | M1 | -1.627 | 1 | 18 | 58 |
| Christmas Island | 5496 km | `X0262149.SAM` | M4 | -1.199 | 1 | 17 | 49 |
| Christmas Island | 5496 km | `X0270649.SAM` | M1 | -1.476 | 1 | 17 | 59 |
| Christmas Island | 5496 km | `X0270949.SAM` | M2 | -1.798 | 1 | 25 | 55 |
| Ascension Island | 9192 km | `A0260730.SAM` | M1 | 1.448 | 1, 4 | 12 to 13 | 59 |
| Ascension Island | 9192 km | `A0261030.SAM` | M3 | 1.431 | 1, 2, 3, 4 | 11 to 18 | 57 |
| Ascension Island | 9192 km | `A0261930.SAM` | M1 | 1.190 | 1, 4 | 11 to 13 | 59 |
| Ascension Island | 9192 km | `A0262230.SAM` | M4 | 1.339 | 1, 2, 3, 4 | 11 to 19 | 55 |
| Ascension Island | 9192 km | `A0270730.SAM` | M1 | 1.363 | 1, 4 | 13 | 58 |
| Ascension Island | 9192 km | `A0271030.SAM` | M2 | 1.626 | 1, 2, 3, 4 | 13 to 18 | 58 |
| Ascension Island | 9192 km | `A0291030.SAM` | M3 | 0.055 | 1, 2, 3, 4 | 15 to 22 | 57 |
| Ascension Island | 9192 km | `A0291930.SAM` | M1 | 0.154 | 1, 2, 3, 4 | 13 to 16 | 59 |
| Ascension Island | 9192 km | `A0292230.SAM` | M4 | 1.016 | 1, 2, 3, 4 | 13 to 21 | 55 |
| Ascension Island | 9192 km | `A0300730.SAM` | M1 | 1.485 | 1, 2, 3, 4 | 14 to 21 | 4 |
| Ascension Island | 9192 km | `A0300755.SAM` | M1 | 1.404 | 1, 2, 3, 4 | 12 to 18 | 47 |
| Ascension Island | 9192 km | `A0301030.SAM` | M2 | 1.750 | 1, 2, 4 | 10 to 18 | 58 |
| Ascension Island | 9192 km | `A0301930.SAM` | M1 | 1.805 | 1, 4 | 13 to 15 | 58 |
| Ascension Island | 9192 km | `A0302230.SAM` | M3 | 1.483 | 1, 3, 4 | 12 to 22 | 57 |
| Ascension Island | 9192 km | `A0310730.SAM` | M1 | 1.095 | 1 | 11 | 28 |
| Ascension Island | 9192 km | `A0312230.SAM` | M2 | 1.574 | 1 | 13 | 28 |
| Ascension Island | 9192 km | `A1260730.SAM` | M1 | 1.473 | 3 | 11 | 59 |
| Ascension Island | 9192 km | `A1261030.SAM` | M3 | 1.431 | 3 | 16 | 57 |
| Ascension Island | 9192 km | `A1261930.SAM` | M1 | 1.195 | 3 | 12 | 59 |
| Ascension Island | 9192 km | `A1262230.SAM` | M4 | 1.346 | 3 | 18 | 55 |
| Ascension Island | 9192 km | `A1270730.SAM` | M1 | 1.377 | 3 | 13 | 55 |
| Ascension Island | 9192 km | `A1291030.SAM` | M3 | 0.060 | 3 | 20 | 55 |
| Ascension Island | 9192 km | `A1291930.SAM` | M1 | 0.149 | 3 | 16 | 59 |
| Ascension Island | 9192 km | `A1292230.SAM` | M4 | 1.022 | 3 | 19 | 55 |
| Ascension Island | 9192 km | `A1300730.SAM` | M1 | 1.408 | 3 | 17 | 59 |
| Ascension Island | 9192 km | `A1301030.SAM` | M2 | 1.762 | 3 | 17 | 57 |
| Ascension Island | 9192 km | `A1301930.SAM` | M1 | 1.813 | 3 | 14 | 59 |
| Ascension Island | 9192 km | `A1302230.SAM` | M3 | 1.478 | 3 | 17 | 52 |

- Distance is the distance from the source to the receiver that the header of the file gives.
- `v` is the speed that section 6 of the description of the data set gives for the first channel of the row.
- Channels are the hydrophones of the file that give an estimate.
- Peak is the height of the strongest arrival above the floor of the multipath intensity profile, for the channels of the row.  The profile is first averaged over 0.2 s of delay, and its floor is the level that a tenth of the delays are below.
- Time is the length of the estimate.

The files of Ascension Island are in folder `A1` of CD 2, those of Heard Island and Kerguelen Island in `H` and `K` of CD 4, and those of Christmas Island in `X` of CD 6.

The table is the result of a run of the script on all 445 channels of the 165 recordings that the description marks with a sequence.  A channel is in the table when its peak is 10 dB or more and the profiles of the two halves of its estimate agree, with a correlation of 0.7 or more.  69 channels of 37 recordings pass, and the table has 68 of them.  On the other channels the estimate fails this test, or `est` does not find the start of the signal and stops with an error.  No channel passes at Cape Town, Goa, Mawson, Tasmania, New Zealand, the Krylov Seamount and the west coast of the United States.  One channel passes at Bermuda, 16185 km from the source, channel 7 of `B0262348.SAM`, but the table does not count it: its profile is one hump about 20 s wide with no single arrival, and it is still falling at both ends of the 31 s of the estimate, so its 10 dB is not a height above a floor.

## Layout

| Folder | Contents |
|--------|----------|
| `src/` | The four functions.  Channels: `est.m` and `plots.m`.  Noise: `fit_noise.m` and `fit_impulsive_noise.m`. |
| `examples/` | `estimate.m`, the end-to-end example of a channel, `noise.m`, that of the noise models, and `sfi_smart_ocean.m` and `heard_island.m`, which estimate a channel from a recording of the SFI Smart Ocean dataset and of the Heard Island Feasibility Test. |
| `figures/` | The pictures of the two examples with data from the sea that this file shows. |
| `tests/` | `testEst.m`, which estimates known channels and checks the results, and `testNoise.m`, which fits noise made from known coefficients. |

## Tests

```matlab
addpath('src', 'tests');
results = runtests('tests')
```

The tests send a known BPSK sequence through a known multipath channel with LMS, RLS and the alternative method, with and without Doppler, and check that `h_hat` matches the impulse response that channel must produce.  They also check the PLL phase and delay drift, the output sizes, the normalization of `h_hat`, and the input checks.  The noise tests mix white Gaussian and alpha-stable noise with known coefficients and check that the fits recover the statistics of that noise; they also check the statistics, the losses and the gradients of the two fits against their definitions and against finite differences, the scaling of the models, and the input checks.  Three tests replay the estimated channel with `replay` from [uwa-channels/matlab](https://github.com/uwa-channels/matlab).  One checks the power of the output.  Two compare the replay of a probe with the output of the true channel: at a steady speed, and at speeds that grow, fall and sway at 3 m/s², with and without delay tracking.  With a speed that changes, the comparison fails when the phase is not aligned with `h_hat`.  One more test generates noise from the fitted models with `noisegen` from that toolbox.  These tests are skipped when the two functions are not on the path.  CI runs them on R2021a and on the latest MATLAB release.

## Functions

| Function | Description |
|----------|-------------|
| `src/est.m` | Adaptive channel estimation with LMS, RLS, SFTF, or the alternative method, which has one update for each symbol, and optional delay tracking via a second-order PLL. |
| `src/plots.m` | Visualization of the estimated channel: time-varying IR, Doppler-delay scattering function, delay-angle (broadband beamforming), multipath intensity profile, PLL phase, and estimation parameters. |
| `src/fit_noise.m` | Mixing coefficients of the Gaussian noise model, from a noise recording. |
| `src/fit_impulsive_noise.m` | Mixing coefficients of the impulsive (symmetric alpha-stable) noise model, from a noise recording. |

## Output format

The estimator produces two structs that are saved alongside the channel data:

**`params`** — physical parameters of the channel.

| Field | Description |
|-------|-------------|
| `fs_delay` | Sampling rate in the delay domain [Hz] |
| `fs_time` | Sampling rate along the time axis [Hz] |
| `fc` | Center frequency [Hz] |

**`meta`** — estimation metadata.

| Field | Description |
|-------|-------------|
| `description` | Free-text description of the experiment |
| `nsd` | Samples per symbol in the delay domain |
| `nst` | Samples per symbol in the time domain |
| `Fs`  | Sample rate of the received signal |
| `K_1`, `K_2` | Anti-causal and causal filter lengths [symbols] |
| `fc` | Center frequency [Hz] |
| `element_spacing` | Array element spacing [m] |
| `vertical` | `true` if vertical array |
| `delay_tracking` | `true` if delay tracking is enabled |
| `limit` | Lower dB limit for plotting |
| `optim` | Optimizer (1: LMS, 2: RLS, 3: SFTF, 4: alternative method) |
| `mu` | LMS step size (when `optim == 1`) |
| `lambda` | Forgetting factor (when `optim == 2`, `3` or `4`) |
| `Kf_1`, `Kf_2` | PLL loop filter coefficients |
| `nslr` | Delay tracking rate (when `delay_tracking == true`) |
| `codename` | Short identifier for the channel |
| `prediction_error` | Optional signal prediction error [dB]; `plots` shows it with the estimation parameters |

The `.mat` file contains `h_hat`, either `theta_hat` or `phi_hat` (depending on the tracking mode), `params`, `meta`, and `version`.

`est` normalizes `h_hat` so that a unit-power signal in the band of the estimate, replayed through all M receivers over the full length of the channel, gives output powers that sum to M.  The response fills 1/`nsd` of the delay band, so the energy of `h_hat` over the taps and the M receivers, averaged over time, is M/`nsd`.  Each receiver keeps its power relative to the others, so a subset of receivers need not give a proportional share of M.  The [file format specification](https://uwa-channels.github.io/docs/file_specifications/) states the same rule.

## Plotting

`plots.m` returns a struct of figure handles.  Saving is left to the caller.

```matlab
% After estimation:
figs = plots(h_hat, theta_hat, params, meta);

% With standalone subplot figures:
figs = plots(h_hat, theta_hat, params, meta, true);

% Export:
exportgraphics(figs.main, "channel.pdf", "Resolution", 300);
exportgraphics(figs.ir, "channel_ir.pdf", "Resolution", 300);
```

To plot a previously saved channel:

```matlab
channel = load('yellow_2.mat');
if isfield(channel, 'phi_hat')
  phase = channel.phi_hat;
else
  phase = channel.theta_hat;
end
figs = plots(channel.h_hat, phase, channel.params, channel.meta);
```

The returned struct `figs` may contain the following fields:

| Field | Description |
|-------|-------------|
| `main` | 2×3 summary figure |
| `ir` | Time-varying impulse response |
| `doppler` | Doppler-delay scattering function |
| `delay_angle` | Delay-angle plot (vertical arrays with M ≥ 13) |
| `mip` | Multipath intensity profile |
| `pll` | PLL phase trajectory |


## Noise models

`fit_noise` and `fit_impulsive_noise` fit the mixing coefficients `beta` from which `noisegen` of [uwa-channels/matlab](https://github.com/uwa-channels/matlab) and [uwa-channels/python](https://github.com/uwa-channels/python) generates noise.  The input is a noise recording without signal, `num_samples`-by-`M`, already filtered to the band of interest and at the sampling rate `Fs` of the model.

```matlab
beta = fit_noise(r, 128);                   % Gaussian noise, lags 0 to 128
beta = fit_impulsive_noise(r, 32, 1.7);     % impulsive noise, lags -32 to 32, alpha = 1.7
```

A noise `.mat` file of the library contains:

| Variable | Description |
|----------|-------------|
| `alpha` | Characteristic exponent of the noise (2: Gaussian, below 2: impulsive) |
| `beta` | Mixing coefficients (`M`-by-`M`-by-number of lags) |
| `Fs` | Sampling rate at which the noise statistics were measured [Hz] |
| `fc` | Center frequency [Hz] |
| `R` | Signal bandwidth [Hz] |
| `version` | Version of the file format |

Both fits scale `beta` as the noise files of the library are scaled: the powers of the `M` receivers of the generated noise sum to `M`.  For impulsive noise, which has no variance, the pseudo-power 2c², with c the scale parameter, takes the place of the power.  The Gaussian fit keeps the power of each receiver relative to the others.  The impulsive fit brings every receiver to the same scale first, so it does not keep it.

`examples/noise.m` shows both fits on synthetic noise.

The two fits are inspired by [NoiseModels.jl](https://github.com/org-arl/NoiseModels.jl), the Julia package of Mandar Chitre for generative noise models.  The Gaussian fit follows M. Chitre, "Generating multichannel colored noise for underwater acoustic simulations," UComms 2024, and the `GaussianNoiseModel` of that package: the same scaling of the channels, the same loss, and the same start value.  Its optimizer is a translation of the L-BFGS method of Optim.jl and of the line search of LineSearches.jl; [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) has the licenses of the three packages.  With the default 100 iterations, `fit_noise` gives the `beta` of the Gaussian noise files of the library from the same recording.  The impulsive fit follows M. Chitre, "Generating multichannel colored impulsive noise" (under review).  It draws random numbers, so its `beta` depends on the seed.  When the loss is still above the threshold of the fit after the last draw, it returns that `beta` with a warning.  With some seeds the fit diverges, and the loss is then far above the threshold; use another seed.

Each fit also returns a struct with its details.  It has the statistic that the fit matches, of the recording and of the model: the covariance between the receivers at each lag for `fit_noise` (`Rbar`, `R`), and the covariation for `fit_impulsive_noise` (`Vbar`, `V`).

## License
The license is available in the [LICENSE](LICENSE) file within this repository.

© 2025-2026, Underwater Acoustic Channels Group.
