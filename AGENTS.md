# AGENTS.md

Notes for coding agents working in this repository.  Read `README.md` for what
the scripts do and for the output format.

## Layout

- `src/est.m` estimates the channel.  Its help block documents every field of
  `data` and `params`.
- `src/plots.m` plots an estimated or a saved channel.
- `src/fit_noise.m` fits the Gaussian noise model to a noise recording.
- `src/fit_impulsive_noise.m` fits the impulsive noise model.
- A function that only one of these four files uses is a local function of
  that file.  Do not give it a file of its own.  A test reaches it through
  the outputs of the public function (`info` of the two fits).
- `examples/estimate.m` is the end-to-end example: it makes a
  synthetic channel, estimates it, saves it in the library format, and plots
  it.
- `examples/noise.m` is the example of the noise models: it makes
  Gaussian and impulsive noise, fits the two models, saves them in the
  library format, and plots their statistics.
- `examples/sfi_smart_ocean.m` is an example with data from the sea:
  it reads a recording of the SFI Smart Ocean dataset
  (doi:10.21227/3aa6-4k33), generates the bits of its aperiodic probe,
  estimates the channel, saves it in the library format, and plots it.  Its
  `pngen` and its settings are those of the green channel in
  `uwa-channels/build_zenodo`, with a filter of 200 ms and PLL gains of 1e-3
  and 1e-7, which give a phase that does not swing.  The user downloads
  `LF_R1_cycle01.wav`; it is not in the repository, so CI does not run this
  example.
- `examples/heard_island.m` is the other example with data from the
  sea: it reads `X0270949.SAM` of the Heard Island Feasibility Test of 1991
  (https://staff.washington.edu/dushaw/heard/data/index.shtml), the signal
  M2 at 57 Hz received at Christmas Island.  Its reader `read_sam` and its
  `pngen` are local functions.  Before the estimate it prepares the
  recording: a band-pass, a resampling by 833/834 for the Doppler of the
  ship, a subtraction of the carrier, which holds half of the power, and a
  cut of the part before the signal.  The carrier is the mean at baseband
  over 255 digits, 22 s; a mean over one period of M3 or M4 does not follow
  its phase.  Do not remove it with a sum over its cycles (`movsum` over 8
  samples): that sum left the middle of the band 23 dB down.  The cut
  starts the recording where the carrier starts, because `est`
  synchronizes on the first peak of its correlation and a peak of the
  noise before the signal misleads it; for the same reason `sync_length`
  is one period.  The settings `sam_file`, `channel`, `signal` and `v`
  select another recording of the test.  The table in `README.md` lists
  the recordings that give an estimate, with the peak that the script
  gives for each.  It comes from a run of the script on every channel with
  a sequence, so run the rows again when a change to the script or to the
  synchronization of `est` can change them.  It saves the inverse of the
  resampling as `f_resamp`.  No channel of the library is from this test;
  the settings are RLS with a memory of two filter lengths and a PLL with a
  damping of 1/sqrt(2), as in `uwa-channels/build_zenodo`.  The user
  downloads the file; it is not in the repository, so CI does not run this
  example.
- `figures/sfi_smart_ocean.png` and `figures/heard_island.png` are the
  pictures of these two examples in `README.md`: `figs.main` of each script,
  saved with `exportgraphics(figs.main, file, 'Resolution', 150)`.  `README.md`
  gives numbers that it reads from them.  Make the pictures again, and check
  those numbers, when a change to `est.m`, `plots.m` or the two scripts
  changes the figure.
- `tests/testEst.m` and `tests/testNoise.m` hold the `matlab.unittest` tests.
- `install.m` adds `src/` and `examples/` to the search path and saves it.

## Running it

```bash
matlab -batch "addpath('src', 'examples'); estimate"
matlab -batch "addpath('src', 'examples'); noise"
```

## Tests

```bash
matlab -batch "addpath('src', 'tests', '../matlab/src'); assertSuccess(runtests('tests'))"
```

`testReplayedPower`, `testReplayRoundTrip` and `testReplayRoundTripInMotion`
need `replay.m` from `uwa-channels/matlab`; the command above assumes a clone
named `matlab` next to this one.  `testNoisegenRoundTrip` needs `noisegen.m`
from the same toolbox.  Without it, these tests are skipped.  Use the current
release of that toolbox: with an old `replay.m` these tests fail with an index
error.  CI (`.github/workflows/ci.yml`) runs the suite on R2021a and on the
latest release, so keep the code working on R2021a.

The tests compare `h_hat` with the impulse response the simulated channel
must produce.  If a change makes them fail, find out why before you change a
threshold: each one sits a few dB from what correct code measures, and the
header of `testEst.m` lists what each test checks.

## The noise fits

The two fits are inspired by NoiseModels.jl, the Julia package of Mandar
Chitre (https://github.com/org-arl/NoiseModels.jl).  Keep that reference in
`README.md` and in the help blocks.

The optimizer in `fit_noise.m` (`lbfgs`, `hagerzhang`) follows Optim.jl 1.13
and LineSearches.jl 7.5 step for step.  The published Gaussian noise files
were fitted with that optimizer, stopped after 100 iterations, before it
converged.  So `beta` depends on every step.  Do not replace the optimizer or
change the order of its operations: `fit_noise` gives the published `beta`
only with these exact steps.

Both fits scale `beta` as the noise files of the library are scaled: the
powers of the M channels of the generated noise sum to M (the pseudo-powers,
for impulsive noise).  `testGaussianScaling` and `testImpulsiveScaling` check
this.  Do not change the scaling.

The impulsive fit follows the fit that made the published file: the
recording at unit scale (median 0, median absolute value 1 for each channel),
sources of scale 1, 3 steps of 0.01 on each draw of 50000 samples, and at most
10 draws, until the loss on 1e6 samples is below 1.5.  That fit did not scale
`beta` at the end and did not stop with an error above the threshold.
`testImpulsiveGradientSteps` depends on these constants.

## File format

`examples/estimate.m` saves channels in the format that `uwa-channels/matlab` and
`uwa-channels/python` read.  The specification is in `CONTRIBUTING.md` of
those repositories.  When `params.delay_tracking` is true, save the phase
output of `est` as `phi_hat`; otherwise save it as `theta_hat`.  Do not change
the saved fields or their axis order unless both toolboxes change with them.

## Conventions

- Each function starts with a help block: an H1 line, the call forms, Inputs,
  Outputs, Example, required files and toolboxes, See also, Author, Email,
  License, and a dated Revision history.
- Two-space indentation.
- Commit messages are one imperative sentence that says what changed and why.

## Citation

`CITATION.cff` cites the arXiv paper (arXiv:2609.03207) and the Zenodo data
(doi:10.5281/zenodo.21287414).
