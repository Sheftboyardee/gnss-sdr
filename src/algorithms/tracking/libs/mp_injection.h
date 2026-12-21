/*!
 * \file mp_injection.h
 * \brief Correlator-level multipath injection: per-ray complex weight and the
 * in-place combine step, extracted so they can be unit-tested without a running
 * flowgraph.
 *
 * WHY THIS EXISTS
 * ---------------
 * The arithmetic used to live inline in
 * dll_pll_veml_tracking::apply_multipath_injection, which reads nitems_read(0)
 * and d_acquisition_gnss_synchro->PRN and therefore cannot be called outside a
 * GNU Radio block. That made the central property of the injector --
 *
 *     a(phi + pi) == -a(phi)
 *
 * -- testable only end to end, through the DLL, the PVT solver and a 40 GB
 * recording. It is not observable there: the DLL uses the NONCOHERENT envelope
 * discriminator dll_nc_e_minus_l_normalized, built from |E| and |L|, so
 *
 *     |R + a e^{i th} R'|^2 = R^2 + a^2 R'^2 + 2 a R R' cos(th)
 *
 * and adding pi negates only the interference term, leaving the echo-power term
 * a^2 R'^2 untouched. The tracked code bias is a function of cos(th), not an odd
 * function of th, so it need not change sign -- and near quadrature it barely
 * changes at all. An end-to-end "did the bias invert" test therefore cannot
 * distinguish a correct injector from a broken one.
 *
 * Splitting the weight out makes the property directly assertable. See
 * test_mp_injection.cc.
 *
 * The legacy arithmetic is unchanged from the inline version, including the use of
 * TWO_PI from MATH_CONSTANTS.h (GNSS_PI is 3.1415926535898, NOT M_PI) and the
 * double -> gr_complex narrowing at the end of ray_weight.
 * Template modes below instead fit unmodified correlations and add clean modeled
 * responses, with a complex amplitude and independently estimated baseline delay.
 */

#ifndef GNSS_SDR_MP_INJECTION_H
#define GNSS_SDR_MP_INJECTION_H

#include "MATH_CONSTANTS.h"
#include <algorithm>
#include <cstddef>
#include <limits>
#include <cmath>
#include <complex>
#include <cstdint>
#include <vector>

namespace mp_injection
{

/*!
 * \brief Deterministic per-PRN initial-phase offset, in radians.
 *
 * A golden-ratio low-discrepancy sequence, so satellites do not fade in unison
 * (which would read as a common-mode oscillator effect rather than independent
 * per-satellite multipath). Being a pure function of PRN, it is reproducible
 * across runs: it is NOT a source of run-to-run nondeterminism.
 *
 * Consequence for anyone designing an experiment: because this is ADDED to the
 * configured phase, `mp_phase_rad = 0` does not give an in-phase echo on any
 * satellite, and a constellation median mixes effective phases spread over
 * [0, 2*pi).
 */
inline double prn_phase_rad(int32_t prn)
{
    return TWO_PI * std::fmod(0.6180339887498949 * static_cast<double>(prn), 1.0);
}


/*!
 * \brief Complex weight of ray j for this PRN at absolute recording time t_abs.
 *
 * Carries the ray amplitude, the configured initial phase, the deterministic
 * per-PRN offset and the slow fading from differential Doppler.
 */
inline std::complex<float> ray_weight(double amp, double phase_rad,
    double diff_doppler_hz, int32_t prn, double t_abs)
{
    const double phase = phase_rad + prn_phase_rad(prn) + TWO_PI * diff_doppler_hz * t_abs;
    return static_cast<std::complex<float>>(amp * std::polar(1.0, phase));
}


/*!
 * \brief Combine the echo taps into the base taps, in place.
 *
 * `corr_outs` holds n_base base taps followed by num_rays blocks of n_base echo
 * taps. Each base tap i accumulates a_j * echo_tap(j, i).
 */
inline void combine(std::complex<float>* corr_outs, int32_t n_base, int32_t num_rays,
    const std::vector<double>& amp, const std::vector<double>& phase_rad,
    const std::vector<double>& diff_doppler_hz, int32_t prn, double t_abs)
{
    for (int32_t i = 0; i < n_base; i++)
        {
            std::complex<float> accu = corr_outs[i];
            for (int32_t j = 0; j < num_rays; j++)
                {
                    accu += ray_weight(amp[j], phase_rad[j], diff_doppler_hz[j], prn, t_abs) *
                            corr_outs[n_base + j * n_base + i];
                }
            corr_outs[i] = accu;
        }
}


// All template coordinates below are mathematical delays in chips. The receiver
// resampler adds a shift to the code index, hence the one explicit sign change.
inline double delay_coordinate(double replica_shift, double samples_per_chip)
{
    return -replica_shift / samples_per_chip;
}

inline std::complex<double> triangle(double u)
{
    return {std::max(1.0 - std::abs(u), 0.0), 0.0};
}

inline bool finite(std::complex<double> z)
{
    return std::isfinite(z.real()) && std::isfinite(z.imag());
}

struct Fit
{
    std::complex<double> amplitude{};
    double delay_chips{0.0};
    double residual{std::numeric_limits<double>::infinity()}; // SSE / data energy
    bool valid{false};
};

// Ordinary complex LS; template is callable so a calibrated complex response can
// replace the triangle without dropping conjugation or changing correlator units.
template <class Response>
inline Fit fit_amplitude(const std::complex<float>* z, const std::vector<double>& s,
    double delay, Response response)
{
    Fit fit;
    fit.delay_chips = delay;
    double energy = 0.0;
    double data_energy = 0.0;
    std::complex<double> numerator{};
    for (size_t i = 0; i < s.size(); ++i)
        {
            const auto r = response(s[i] - delay);
            if (!std::isfinite(s[i]) || !finite(r) || !finite(z[i])) return fit;
            energy += std::norm(r);
            data_energy += std::norm(std::complex<double>(z[i]));
            numerator += std::conj(r) * std::complex<double>(z[i]);
        }
    if (!std::isfinite(delay) || energy <= 1e-12 || data_energy <= 1e-12) return fit;
    fit.amplitude = numerator / energy;
    double error = 0.0;
    for (size_t i = 0; i < s.size(); ++i)
        error += std::norm(std::complex<double>(z[i]) - fit.amplitude * response(s[i] - delay));
    fit.residual = error / data_energy;
    fit.valid = finite(fit.amplitude) && std::isfinite(fit.residual);
    return fit;
}

// A fixed 17-tap bank covers both sides of every admissible peak, independently
// of the DLL's narrow/wide E/P/L spacing and independently of the ray count.
inline std::vector<double> estimation_coordinates()
{
    std::vector<double> s;
    for (int i = -8; i <= 8; ++i) s.push_back(i * 0.25);
    return s;
}

inline Fit fit_triangle(const std::complex<float>* z, const std::vector<double>& s,
    double max_residual, bool previous_valid, double previous_delay, double max_step)
{
    Fit best;
    int best_index = -1;
    // Fixed, declared search window [-0.75, 0.75], resolution 0.005 chip.
    for (int k = 0; k <= 300; ++k)
        {
            auto fit = fit_amplitude(z, s, -0.75 + 0.005 * k, triangle);
            if (fit.valid && fit.residual < best.residual)
                {
                    best = fit;
                    best_index = k;
                }
        }
    // A boundary minimum indicates inadequate coverage; never anchor an echo to
    // a clipped peak. Continuity is a rejection gate, not a forced local minimum.
    best.valid = best.valid && best_index > 0 && best_index < 300 &&
                 best.residual <= max_residual &&
                 (!previous_valid || std::abs(best.delay_chips - previous_delay) <= max_step);
    return best;
}

struct Ray
{
    double delay_chips;
    std::complex<double> gain;
    int path_id{-1};
};

inline std::complex<double> manual_weight(double amp, double phase, double fd,
    int32_t prn, double midpoint, double duration)
{
    // Integral of exp(i*2*pi*fd*t) over a dwell, relative to a constant baseline
    // carrier/data frame. This does not model a navigation bit transition.
    const double x = GNSS_PI * fd * duration;
    const double sinc = std::abs(x) < 1e-8 ? 1.0 : std::sin(x) / x;
    return amp * sinc * std::polar(1.0, phase + prn_phase_rad(prn) + TWO_PI * fd * midpoint);
}

// Compute everything before mutating any base output. Invalid or overflowing
// additions suspend the whole integration, never partially modify its taps.
template <class Response>
inline bool add_template(std::complex<float>* outputs, const std::vector<double>& s,
    const Fit& fit, const std::vector<Ray>& rays, Response response)
{
    if (!fit.valid || !finite(fit.amplitude) || !std::isfinite(fit.delay_chips)) return false;
    for (const auto& ray : rays)
        if (!std::isfinite(ray.delay_chips) || ray.delay_chips < 0.0 || !finite(ray.gain)) return false;
    bool nonzero = false;
    for (const auto& ray : rays) nonzero = nonzero || ray.gain != std::complex<double>{};
    if (!nonzero) return true; // bit-exact no-op, including signed zeros
    std::vector<std::complex<float>> result(s.size());
    for (size_t i = 0; i < s.size(); ++i)
        {
            std::complex<double> echo{};
            for (const auto& ray : rays)
                echo += ray.gain * response(s[i] - fit.delay_chips - ray.delay_chips);
            const auto value = std::complex<double>(outputs[i]) + fit.amplitude * echo;
            if (!finite(value) || std::abs(value.real()) > std::numeric_limits<float>::max() ||
                std::abs(value.imag()) > std::numeric_limits<float>::max()) return false;
            result[i] = static_cast<std::complex<float>>(value);
        }
    std::copy(result.begin(), result.end(), outputs);
    return true;
}

/*
 * O20 delay smoothing ("absolute_ll").
 *
 * The fitted delay d_k is the LOS peak relative to the loop's code phase. The
 * echo pulls the DLL, so that relative position genuinely moves; smoothing it
 * in the loop frame would lag that motion. Instead the LOS ARRIVAL TIME in the
 * recording is smoothed (smooth for a static recording) and the loop's own
 * epoch time is subtracted again, so DLL motion passes through exactly and only
 * fit noise is filtered.
 *
 * Loop code-epoch time. The resampler (volk_gnsssdr_32f_xn_resampler_32f_xn)
 * evaluates the local code at index floor(step*n + shift - rem). For the prompt
 * (shift 0) the index wraps to 0, i.e. the code epoch, at n = rem/step samples
 * AFTER the block start. With rem in code samples and step in code samples per
 * input sample, rem/step input samples = rem_code_phase_samples. Hence
 *     e_k = start_k + rem_code_phase_samples_k / fs      (start_k in seconds).
 */
inline double loop_epoch_time(double start_s, double rem_code_phase_samples, double fs)
{
    return start_s + rem_code_phase_samples / fs;
}

// Consecutive, unwrapped code-epoch index: each step rounds the elapsed time in
// nominal code periods individually, so slow code-Doppler drift never slips it.
inline int64_t next_epoch_index(bool have_previous, int64_t previous_index,
    double previous_epoch_s, double epoch_s, double code_period_s)
{
    if (!have_previous) return 0;
    return previous_index + static_cast<int64_t>(std::llround((epoch_s - previous_epoch_s) / code_period_s));
}

class DelaySmoother
{
public:
    // Fixed for O20: W = 0.2 s, >= 100 points spanning >= 0.1 s, reset on a gap > 50 ms.
    static constexpr double window_s = 0.2;
    static constexpr size_t min_points = 100;
    static constexpr double min_span_s = 0.1;
    static constexpr double max_gap_s = 0.05;

    void reset() { points_.clear(); }
    size_t size() const { return points_.size(); }

    // r = residual LOS arrival: (e_k - n_k*T) + d_k / chip_rate, seconds; t = e_k.
    void add(double t, int64_t n, double r)
    {
        if (!points_.empty() && (t - points_.back().t > max_gap_s || t <= points_.back().t)) points_.clear();
        points_.push_back({t, n, r});
        prune(t);
    }

    // Drop points older than the window relative to t (also used when the
    // current fit is not added).
    void prune(double t)
    {
        size_t first = 0;
        while (first < points_.size() && points_[first].t < t - window_s) ++first;
        if (first) points_.erase(points_.begin(), points_.begin() + static_cast<std::ptrdiff_t>(first));
    }

    // Local-linear LS of r on n over the window, evaluated at n_eval. Centred.
    bool predict(int64_t n_eval, double t_eval, double& r_hat) const
    {
        if (points_.size() < min_points) return false;
        if (points_.back().t - points_.front().t < min_span_s) return false;
        if (t_eval - points_.back().t > max_gap_s) return false;
        double mn = 0.0, mr = 0.0;
        const auto n0 = points_.front().n;
        for (const auto& p : points_)
            {
                mn += static_cast<double>(p.n - n0);
                mr += p.r;
            }
        mn /= static_cast<double>(points_.size());
        mr /= static_cast<double>(points_.size());
        double sxx = 0.0, sxy = 0.0;
        for (const auto& p : points_)
            {
                const double x = static_cast<double>(p.n - n0) - mn;
                sxx += x * x;
                sxy += x * (p.r - mr);
            }
        if (!(sxx > 0.0)) return false;
        r_hat = mr + (sxy / sxx) * (static_cast<double>(n_eval - n0) - mn);
        return std::isfinite(r_hat);
    }

private:
    struct Point
    {
        double t;
        int64_t n;
        double r;
    };
    std::vector<Point> points_;
};

// Amplitude refit at a given (smoothed) delay on the unmodified bank, with the
// residual gate applied to the refit.
template <class Response>
inline Fit refit_at(const std::complex<float>* z, const std::vector<double>& s,
    double delay, double max_residual, Response response)
{
    auto fit = fit_amplitude(z, s, delay, response);
    fit.valid = fit.valid && fit.residual <= max_residual;
    return fit;
}

}  // namespace mp_injection

#endif  // GNSS_SDR_MP_INJECTION_H
