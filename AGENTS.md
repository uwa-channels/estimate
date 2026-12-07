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
- `examples/example_estimate.m` is the end-to-end example: it makes a
  synthetic channel, estimates it, saves it in the library format, and plots
  it.
- `examples/example_noise.m` is the example of the noise models: it makes
  Gaussian and impulsive noise, fits the two models, saves them in the
  library format, and plots their statistics.
- `tests/testEst.m` and `tests/testNoise.m` hold the `matlab.unittest` tests.
- `install.m` adds `src/` and `examples/` to the search path and saves it.

## Running it

```bash
matlab -batch "addpath('src', 'examples'); example_estimate"
matlab -batch "addpath('src', 'examples'); example_noise"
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

`example_estimate.m` saves channels in the format that `uwa-channels/matlab` and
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
