# Correlator-level multipath injection

This fork supports three explicitly named injection models. Injection remains after
correlation and before DLL/PLL, C/N0, lock metrics, and dumps. The input IQ is unchanged.
`multipath_enable=false` allocates no extra taps and bypasses injection.

| `Tracking_1C.mp_model` | Echo source | Extra correlation taps |
|---|---|---|
| `legacy_shifted_recording` (default) | Shifted correlations of the received recording | 3 per ray for GPS L1 C/A |
| `template_manual` | Clean triangle with the existing manual rays | 17 total |
| `template_itu` | Clean triangle with a saved per-PRN channel history | 17 total |

<<<<<<< Updated upstream
## Verification status

As of September 21, 2026 injection reaches the
correlators and tracking loops, but the old negative echo-tap offset produced negative
pseudorange bias at delays of 0.15 and 0.30 chips with about 99% row retention.
The offset is now positive in the resampler's convention. **The corrected build still
requires the recording validation below.**
=======
The default preserves old configurations; **select `template_manual` explicitly to
migrate the sweep**. The triangle modes currently accept GPS L1 C/A only. Other
signals require their own calibrated correlation response and are rejected.
Unknown model names and channel files supplied to a non-channel mode fail explicitly.

## What changed and why
>>>>>>> Stashed changes

The old mode adds measured, shifted correlations, which include shifted noise,
existing multipath, interference, and potentially spoofing. The new modes add

```
C_out(s_i) = C_rec(s_i) + A_hat * sum_j a_j * R(s_i - tau_hat - Delta_j)
R(u) = max(1 - abs(u), 0)
```

There is no extra LOS triangle. The baseline recording remains intact, and the
echo shape is evaluated analytically. `a_j` is relative complex amplitude;
`A_hat` is in the receiver's actual summed-correlator units, with no additional
sample-count multiplier. This is a baseline-relative experiment: the fitted
component is not guaranteed authentic LOS, especially in spoofed recordings.

The cheap proposed E/P/L amplitude-only fit is insufficient once the injected DLL
moves away from the baseline peak. We therefore append **17 unmodified estimation
taps at -2 through +2 chips, spaced 0.25 chip**, independent of ray count and normal
E/P/L spacing. For every integration we search baseline delay over **[-0.75, +0.75]
chips in 0.005-chip increments**, solving

```
A_hat(tau) = sum(conj(r_i(tau)) * z_i) / sum(abs(r_i(tau))^2)
```

and minimizing residual energy. The helper retains complex conjugation so a future
complex calibrated response can use the same amplitude-fit and echo-add interfaces.
The runtime delay search currently uses the triangle only.

The search estimates displacement relative to the current prompt, rather than
anchoring the baseline to it. Both sides of every admissible triangle peak lie in
the estimation bank. This is a bounded local baseline estimator, not an independent
uninjected tracking loop: motion beyond the search window, strong interference,
and template mismatch can still invalidate or bias it. Three base taps plus 17
estimation taps cost more than the legacy one-ray case; the cost is independent of
ray count. Grid fitting also adds CPU work and requires receiver-level profiling.

The resampler uses `code_index = floor(code_phase + shift - remnant)`. The explicit
conversion is **mathematical delay = -shift / local_code_samples_per_chip**. A positive
excess delay moves the echo to a larger mathematical delay. Do not infer its sign
from the receiver's E/L pointer names. RF samples/chip are not used in this conversion.

## Fit, lock, timing, and failure policy

Template estimation runs before onset, without mutating its tap bank. Every fit
requires finite data/amplitude, nonzero template/data energy, a minimum strictly
inside the search window, and acceptable normalized squared residual. A previously
accepted fit also imposes a continuity limit in prompt-relative coordinates.
Defaults are `mp_fit_max_residual=0.25` and `mp_fit_max_step_chips=0.10` per correlation
interval. These are initial operating thresholds, not validated SNR-independent
constants: inspect fit coverage and residuals on the intended recording before
interpreting detector scores.

Injection requires pull-in completion, zero current lock-failure counters, and the
previously available C/N0 and carrier-lock estimates meeting receiver thresholds.
It is suspended for an invalid fit/channel or nonfinite/overflowing addition.
No previous amplitude or channel is held. A rejected fit or lock failure clears
the continuity reference, allowing a subsequent valid fit to recover; diagnostics
expose this suspension. Reacquisition resets estimator state and invalid counts.
All output values are computed before any are committed, preventing partial updates.

Onset compares **integration start time** (`nitems_read(0)/fs`) against `mp_onset_s`.
An integration straddling onset remains clean. Channel/phase time uses absolute
recording time at the **midpoint** of the actual correlation call, whose duration is
`vector_length/fs`; it does not restart at onset or acquisition. Extended tracking
accumulates these individual calls downstream. There is no onset ramp or amplitude
smoothing. A constant navigation-bit sign is carried by the complex fitted amplitude;
transitions within a correlation call and residual-carrier effects are not modeled
explicitly and remain validation requirements.

## Manual-template configuration

```ini
Tracking_1C.multipath_enable=true
Tracking_1C.mp_model=template_manual
Tracking_1C.mp_num_rays=1
Tracking_1C.mp_onset_s=120
Tracking_1C.mp_delay_chips_0=0.30
Tracking_1C.mp_amp_0=0.5
Tracking_1C.mp_phase_rad_0=0.0
Tracking_1C.mp_diff_doppler_hz_0=2.0
Tracking_1C.mp_fit_max_residual=0.25
Tracking_1C.mp_fit_max_step_chips=0.10
Tracking_1C.mp_diagnostics_file=./mp_fit
```

Manual rays retain the original golden-ratio PRN offset:
`theta_p = 2*pi*frac(0.6180339887498949*p)`. This is a deterministic phase choice,
not a generator of independent physical channels. For a truly in-phase static ray
on PRN p, configure `mp_phase_rad_0=-theta_p` and `mp_diff_doppler_hz_0=0`.

The template manual weight is

```
amp * exp(i*(phase + theta_p + 2*pi*fd*t_mid)) * sin(pi*fd*T)/(pi*fd*T)
```

with the sinc limit 1 at zero. It integrates differential Doppler over the dwell
under a constant baseline carrier/data approximation. Legacy arithmetic remains
unchanged and evaluates phase at the interval start without this sinc factor.

Ray defaults remain delay 0.5 chip, amplitude 0.5, phase 0, Doppler 2 Hz; `_1`, `_2`,
etc. select additional rays. Delays must be nonnegative and all values finite.
Signed amplitudes remain allowed. At most 64 rays are accepted. Zero manual rays
disable injection; zero gains leave fixed-input correlator outputs exactly unchanged.

## Saved-channel (`template_itu`) adapter

This implements an input adapter, **not an ITU-R P.681 channel generator or a claim
of ITU conformance**. Supply a realization from a separately pinned and validated
physical-statistical model. Archive its generator/version, scenario, motion,
satellite geometry, seed, phase reference, CSV hash, and normalization interval.
The SPIRAL manifest/runner/provenance code is outside this receiver change and must
emit these settings and keep results partitioned by injection model.

```ini
Tracking_1C.multipath_enable=true
Tracking_1C.mp_model=template_itu
Tracking_1C.mp_num_rays=32
Tracking_1C.mp_cir_file=/path/to/saved_channel.csv
Tracking_1C.mp_onset_s=120
Tracking_1C.mp_itu_los_floor=0.000001
Tracking_1C.mp_itu_max_gap_s=0.1
Tracking_1C.mp_itu_scale=1.0
Tracking_1C.mp_diagnostics_file=./itu_fit
```

`mp_num_rays` is the maximum reflected-path count per PRN/epoch in this mode;
manual per-ray keys are ignored. The mandatory adapter header and columns are:

```csv
# gnss-sdr-cir-v1 absolute_delay_s absolute_complex_gain phase_complete recording_time_s
time_s,prn,path_id,is_los,delay_s,gain_real,gain_imag
0,3,0,1,0.001,1,0
0,3,1,0,0.0010003,0.3,0.2
0.1,3,0,1,0.001,1,0
0.1,3,1,0,0.0010003,0.31,0.19
```

This short example covers only 0 to 0.1 seconds; production files must cover the
actual experiment, including onset. Times are recording seconds, delays are
absolute seconds, and complex gains already include propagation/carrier phase
and differential Doppler. Rows must be sorted strictly by **(PRN, time, path_id)**,
with no duplicates, GPS PRNs 1..32, nonnegative integer path IDs, exactly one LOS
row at each epoch, at least two epochs per PRN, and no negative excess delays.
Nonfinite values, malformed rows, unsupported headers, or ray-limit violations
reject the file at construction.

For each valid PRN/time, the adapter linearly interpolates **complex Cartesian
gains** and absolute delays between adjacent epochs with matching path IDs/LOS
flags, then computes `Delta=(tau_j-tau_LOS)*1023000` and `a=g_j/g_LOS`.
The LOS is excluded from the injected sum. There is **no extra golden-ratio phase,
Doppler rotation, or carrier phase derived from delay**.

Cartesian interpolation requires sufficiently dense generator output; it can reduce
magnitudes between rotating endpoints and is not phase-unwrapped interpolation.
Endpoint coefficients must use a consistent carrier reference. A topology change
suspends its interval; encode births/deaths with explicit zero-gain endpoint rows
and stable IDs to interpolate a transition. IDs must retain their physical meaning.

Missing PRNs, before-file/after-file times, excessive gaps, and weak LOS suspend
injection. The LOS-floor test also checks the minimum gain along the interpolated
complex segment, preventing a hidden zero crossing between nonzero endpoints.
A correlation interval must fit inside one interpolation segment; cross-segment
intervals suspend. Its relative ray delay variation must be <=0.01 chip and complex
gain variation <=10% of midpoint magnitude, bounding the midpoint approximation.
These restrictions and the configured update interval must be checked against the
actual generator. The reader never silently continues the last channel beyond EOF.

This mode retains the recorded LOS/background. It does not recreate modeled LOS
attenuation or blockage: weak/blocked modeled LOS invalidates additive-relative
injection, rather than scaling the recorded noise or dividing by a clamped LOS.

`mp_itu_scale=1` preserves native relative gains. A different finite nonnegative
value is one **fixed scale for the saved realization**, preserving its fading.
For controlled-SMR runs, calculate it externally from a declared interval-average
nominal ray power: `sqrt(10^(-SMR_target/10)/Pbar)`. Reject zero-power realizations for
finite target SMR. The receiver does no instantaneous normalization. Report nominal
SMR from `-10*log10(sum(abs(a_j)^2))`; this is not instantaneous coherent power.

## Diagnostics and validation

Template modes require `mp_diagnostics_file`; each channel writes
`<prefix>.ch<N>.csv`. Use a new prefix/directory for each run. Parent directories must
exist. The file is opened once per receiver channel and contains PRN, midpoint time,
model, status, complex A, fitted delay, normalized residual, ray power, invalid count,
C/N0, carrier lock, fit/channel validity, and effective rays as
`delay_chips:gain_real:gain_imag:path_id;...`. Manual path IDs are -1 (configured order).
Failure to open or write diagnostics fails explicitly. Startup logs record resolved
parameters, model, template/search version, limits, channel path, and fixed scale.

The estimate uses noisy received correlations, so injected echoes have correlated
estimation uncertainty. They avoid copying whole shifted noise correlations;
they are not noise-independent. Ideal-triangle mismatch, front-end filtering,
existing multipath/spoofing, and transitions remain limitations.

Standalone tests (no GNU Radio or recording required):

```sh
g++ -std=c++17 -O2 -Wall -Wextra \
  -I src/algorithms/tracking/libs -I src/core/system_parameters \
  mp_injection_test/test_mp_injection.cc -o /tmp/test_mp_injection
/tmp/test_mp_injection
# Alternatively:
cmake -S mp_injection_test -B /tmp/mp-test-build
cmake --build /tmp/mp-test-build
ctest --test-dir /tmp/mp-test-build --output-on-failure
```

`mp_injection_test/run_in_colab.py` now uploads all four required sources, including
`mp_channel.h`, and runs optimized and sanitizer builds. Tests cover legacy weights,
complex LS/conjugation, displaced peaks, fit failure/continuity, no-op/overflow,
Doppler time integration, correlated-noise Monte Carlo, channel validation, and an
independent sampled C/A correlation check including both delay signs and complex
phases. That reference uses the scalar resampler indexing equation; it does not run
the linked VOLK/GNU Radio block or reproduce front-end filtering.

<<<<<<< Updated upstream
- [src/algorithms/tracking/libs/dll_pll_conf.h](src/algorithms/tracking/libs/dll_pll_conf.h) /
  [.cc](src/algorithms/tracking/libs/dll_pll_conf.cc) — new config fields + parser.
- [src/algorithms/tracking/gnuradio_blocks/dll_pll_veml_tracking.h](src/algorithms/tracking/gnuradio_blocks/dll_pll_veml_tracking.h) /
  [.cc](src/algorithms/tracking/gnuradio_blocks/dll_pll_veml_tracking.cc) — tap
  augmentation, `update_multipath_shifts()`, `apply_multipath_injection()`, gating.

The adapter chain (`GpsL1CaDllPllTracking` → `BaseDllPllTracking` →
`Dll_Pll_Conf::SetFromConfiguration`) needs no change; the new keys are read generically
for any tracking role.
=======
Before interpreting detector scores, build the full receiver and run same-binary
clean, legacy, manual-template, and channel-template references. Audit onset,
lock/fit coverage, estimator displacement under feedback, bit transitions, residual
Doppler, extended integration, and calibrated-template mismatch. Retain row coverage
and per-PRN diagnostics. Do not expect a pi phase flip to exactly negate nonlinear
DLL bias, and do not treat whole-flowgraph bitwise reproducibility as established
by fixed-input tests. Keep historical shifted-recording results separately labeled.
>>>>>>> Stashed changes
