/*!
 * \file test_o20.cc
 * \brief O20 tests: defaults, CIR-epoch averaging, delay-smoothing truth tests
 * (with a wrong-sign negative control) and echo-fidelity checks.
 *
 * Standalone, like test_mp_injection.cc:
 *   g++ -std=c++17 -O2 -I src/algorithms/tracking/libs -I src/core/system_parameters \
 *       mp_injection_test/test_o20.cc -o /tmp/test_o20 && /tmp/test_o20
 * Exit status 0 = all checks passed. Plan: SPIRAL HK-multipath/injector_fix_20261221/PLAN.md §3.4.
 */

#include "mp_injection.h"
#include "mp_channel.h"
#include <cmath>
#include <complex>
#include <cstdio>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace
{
int g_failures = 0;
int g_checks = 0;

void check(bool ok, const std::string& what)
{
    g_checks++;
    if (!ok)
        {
            g_failures++;
            std::printf("  FAIL  %s\n", what.c_str());
        }
}

constexpr double CHIP = 1023000.0;
constexpr double FS = 25e6;
constexpr double T_CODE = 1e-3;
const char* HEADER = "# gnss-sdr-cir-v1 absolute_delay_s absolute_complex_gain phase_complete recording_time_s\n"
                     "time_s,prn,path_id,is_los,delay_s,gain_real,gain_imag\n";

struct TestRay
{
    double delay_chips, amp, phase, fd;
};

// Writes an O16-style CIR (unit LOS, fixed delays, rotating gains) at the given knots.
std::string cir_text(int prn, const std::vector<double>& knots, const std::vector<TestRay>& rays,
    double los_gain = 1.0, double moving_delay = 0.0, int drop_ray_at = -1)
{
    std::ostringstream o;
    o.precision(17);
    o << HEADER;
    for (size_t k = 0; k < knots.size(); ++k)
        {
            const double t = knots[k];
            o << t << ',' << prn << ",0,1,0," << (k == 2 ? los_gain : 1.0) << ",0\n";
            for (size_t j = 0; j < rays.size(); ++j)
                {
                    if (static_cast<int>(k) == drop_ray_at && j == rays.size() - 1) continue;
                    const double ph = rays[j].phase + 2 * GNSS_PI * rays[j].fd * t;
                    const double d = rays[j].delay_chips / CHIP + (j == 0 ? moving_delay * static_cast<double>(k) : 0.0);
                    o << t << ',' << prn << ',' << j + 1 << ",0," << d << ',' << rays[j].amp * std::cos(ph) << ','
                      << rays[j].amp * std::sin(ph) << '\n';
                }
        }
    return o.str();
}

mp_injection::Channel make_channel(const std::string& text)
{
    mp_injection::Channel c;
    std::istringstream s(text);
    c.read(s, 4);
    return c;
}

// Independent reference: exact mean over [t0,t1] of the linearly interpolated
// complex gain of path j, from the knot table (long double).
std::complex<long double> analytic_mean(const std::vector<double>& knots, const TestRay& r, double t0, double t1)
{
    auto g = [&](double t) {
        const long double ph = static_cast<long double>(r.phase) + 2.0L * 3.14159265358979323846L * r.fd * t;
        return std::complex<long double>(r.amp * std::cos(ph), r.amp * std::sin(ph));
    };
    std::complex<long double> acc{};
    for (size_t k = 0; k + 1 < knots.size(); ++k)
        {
            const long double a = std::max<long double>(knots[k], t0), b = std::min<long double>(knots[k + 1], t1);
            if (b <= a) continue;
            const auto ga = g(knots[k]), gb = g(knots[k + 1]);
            auto lin = [&](long double t) { return ga + (gb - ga) * ((t - knots[k]) / (knots[k + 1] - knots[k])); };
            acc += (b - a) * 0.5L * (lin(a) + lin(b));  // trapezoid is exact for linear segments
        }
    return acc / static_cast<long double>(t1 - t0);
}

// ---------------------------------------------------------------- U1 defaults
void test_u1_defaults()
{
    std::printf("U1 defaults\n");
    const std::vector<double> knots{0.0, 0.023, 0.046, 0.069, 0.092};
    const std::vector<TestRay> rays{{0.8, 0.5, 0.3, 2.1}, {1.2, 0.3, 1.7, -1.4}};
    const auto c = make_channel(cir_text(7, knots, rays));
    for (double t0 : {0.0011, 0.0305, 0.0587})
        {
            const double t1 = t0 + 1e-3;
            std::vector<mp_injection::Ray> a, b;
            bool straddled = true;
            const bool oka = c.average(7, t0, t1, CHIP, 0.5, 0.05, 1.0, a, straddled);
            const bool okb = c.sample(7, 0.5 * (t0 + t1), CHIP, 0.5, 0.05, 1.0, b, 0.5 * (t1 - t0));
            bool same = oka == okb && a.size() == b.size() && !straddled;
            for (size_t j = 0; same && j < a.size(); ++j)
                same = a[j].delay_chips == b[j].delay_chips && a[j].gain == b[j].gain && a[j].path_id == b[j].path_id;
            check(oka && same, "average == sample bit for bit without a straddle (t0=" + std::to_string(t0) + ")");
        }
    // Smoothing off: the tracking block uses `fit` unchanged; refit at the raw
    // delay reproduces fit_amplitude exactly.
    const auto s = mp_injection::estimation_coordinates();
    std::vector<std::complex<float>> z;
    for (double x : s) z.emplace_back(static_cast<std::complex<float>>(std::complex<double>(0.7, -0.2) * mp_injection::triangle(x - 0.123)));
    const auto raw = mp_injection::fit_triangle(z.data(), s, 0.25, false, 0.0, 0.25);
    const auto re = mp_injection::refit_at(z.data(), s, raw.delay_chips, 0.25, mp_injection::triangle);
    check(raw.valid && re.valid && re.amplitude == raw.amplitude && re.residual == raw.residual,
        "refit at the raw delay reproduces the raw fit exactly");
}

// ---------------------------------------------------------------- U2 average
void test_u2_average()
{
    std::printf("U2 average\n");
    const std::vector<double> knots{0.0, 0.023, 0.0461234567, 0.069, 0.092};  // one off-grid knot
    const std::vector<TestRay> rays{{0.8, 0.5, 0.3, 2.9}, {1.2, 0.3, 1.7, -1.4}};
    const auto c = make_channel(cir_text(3, knots, rays));
    check(c.unit_los_fixed_delays(), "O16-type channel is in scope");
    struct Case
    {
        double t0;
        bool straddle;
        const char* name;
    };
    for (const auto& cs : {Case{0.0225, true, "straddles 0.023"}, Case{0.04569, true, "straddles off-grid knot"},
             Case{0.022, false, "ends exactly on a knot"}, Case{0.023, false, "starts exactly on a knot"},
             Case{0.0301, false, "ordinary"}})
        {
            const double t0 = cs.t0, t1 = cs.t0 + 1e-3;
            std::vector<mp_injection::Ray> out;
            bool straddled = false;
            const bool ok = c.average(3, t0, t1, CHIP, 0.5, 0.05, 1.0, out, straddled);
            check(ok, std::string("average valid: ") + cs.name);
            check(straddled == cs.straddle, std::string("straddle flag: ") + cs.name);
            double worst = 0.0;
            for (size_t j = 0; ok && j < rays.size(); ++j)
                {
                    const auto ref = analytic_mean(knots, rays[j], t0, t1);
                    worst = std::max(worst, static_cast<double>(std::abs(std::complex<long double>(out[j].gain) - ref)));
                    check(std::abs(out[j].delay_chips - rays[j].delay_chips) < 1e-9, std::string("fixed delay kept: ") + cs.name);
                }
            check(ok && worst < 1e-12, std::string("analytic piecewise mean within 1e-12: ") + cs.name +
                                           " (" + std::to_string(worst) + ")");
        }
    std::vector<mp_injection::Ray> out;
    bool st = false;
    {
        const std::vector<double> gap{0.0, 0.023, 0.1, 0.123};
        const auto g = make_channel(cir_text(3, gap, rays));
        check(!g.average(3, 0.0225, 0.0235, CHIP, 0.5, 0.05, 1.0, out, st), "suspends across a gap > max_gap");
    }
    {
        const auto t = make_channel(cir_text(3, knots, rays, 1.0, 0.0, 2));
        check(!t.average(3, 0.0455, 0.0465, CHIP, 0.5, 0.05, 1.0, out, st), "suspends on a topology change");
    }
    {
        // LOS gain 0.2 at the third knot: below the 0.5 floor -> suspend there.
        const auto l = make_channel(cir_text(3, knots, rays, 0.2));
        check(!l.average(3, 0.0455, 0.0465, CHIP, 0.5, 0.05, 1.0, out, st), "suspends under the LOS floor");
        check(!l.unit_los_fixed_delays(), "non-unit LOS is out of scope");
    }
    {
        const auto m = make_channel(cir_text(3, knots, rays, 1.0, 1e-9));
        check(!m.unit_los_fixed_delays(), "moving delay is out of scope");
    }
}

// ------------------------------------------------- U3 delay truth (+ U3n)
// Resampler semantics, independently of loop_epoch_time: the volk generic
// kernel's index for the prompt at sample n is floor(step*n - rem) (float).
// The epoch is the first sample whose index is >= 0 after the wrap from < 0.
int volk_wrap_sample(double rem_code_chips, double step_chips)
{
    for (int n = 0; n < 8; ++n)
        {
            const int idx = static_cast<int>(std::floor(static_cast<float>(step_chips) * static_cast<float>(n) - static_cast<float>(rem_code_chips)));
            if (idx >= 0) return n;
        }
    return -1;
}

void test_u3_epoch_semantics()
{
    std::printf("U3 epoch-time semantics vs the volk resampler\n");
    std::mt19937 rng(20261221);
    std::uniform_real_distribution<double> u(0.05, 0.95);
    int ok_plus = 0, ok_minus = 0, n = 0;
    const double step = CHIP / FS;  // chips per input sample (samples_per_chip = 1 for GPS C/A)
    for (int i = 0; i < 2000; ++i)
        {
            const double rem_samples = u(rng);
            const double rem_chips = CHIP * rem_samples / FS;  // as update_tracking_vars stores it
            const int wrap = volk_wrap_sample(rem_chips, step);
            const double start = 100.0;
            const double plus = (mp_injection::loop_epoch_time(start, rem_samples, FS) - start) * FS;
            const double minus = -rem_samples;  // the revision-1 formula, start - rem/fs
            ok_plus += (wrap - 1 < plus && plus <= wrap);
            ok_minus += (wrap - 1 < minus && minus <= wrap);
            ++n;
        }
    check(ok_plus == n, "e_k = start + rem/fs lies in the sample interval where the volk index wraps (" +
                            std::to_string(ok_plus) + "/" + std::to_string(n) + ")");
    check(ok_minus == 0, "negative control: start - rem/fs never does (" + std::to_string(ok_minus) + ")");
}

struct ChainResult
{
    double rms, max_abs, amp_err, phase_err;
};

// Emulates the tracking block's bookkeeping (update_tracking_vars) for a loop
// whose code epochs follow e_true(k), and an LOS arriving at a_true(k).
ChainResult run_chain(bool correct_sign, double los_step_chips, unsigned seed, bool print_blocks)
{
    std::mt19937 rng(seed);
    std::normal_distribution<double> white(0.0, 0.05);  // raw fit-delay noise, chips
    const int N = 3000;                                    // 3 s
    const double eps = -3e-6;                              // code Doppler: rem sweeps a full sample every ~13 ms
    auto a_true = [&](int k) {
        const double t = k * T_CODE;
        return 100.0 + t * (1 + eps) + 2e-9 * t * t + (k >= 1800 ? los_step_chips / CHIP : 0.0);
    };
    auto loop_motion = [&](int k) {  // DLL motion relative to the LOS, chips
        const double t = k * T_CODE;
        return 0.1 * std::sin(2 * GNSS_PI * 1.0 * t) + 0.05 * std::sin(2 * GNSS_PI * 3.0 * t + 0.4) + (k >= 900 ? 0.05 : 0.0);
    };
    auto e_true = [&](int k) { return a_true(k) - (0.02 + loop_motion(k)) / CHIP; };
    // Receiver state from the update rule: start_{k+1} = start_k + floor(K)/fs,
    // rem_{k+1} = K - floor(K), K = T_prn_samples_k + rem_k.
    double start_samples = std::floor(e_true(0) * FS);
    double rem = e_true(0) * FS - start_samples;
    mp_injection::DelaySmoother sm;
    bool have = false;
    int64_t idx = 0;
    double prev_e = 0.0;
    double se = 0.0, mx = 0.0;
    int count = 0;
    std::complex<double> amp_ref(0.8, 0.3), amp_rec{};
    const auto s = mp_injection::estimation_coordinates();
    for (int k = 0; k < N; ++k)
        {
            const double start = start_samples / FS;
            const double e = correct_sign ? mp_injection::loop_epoch_time(start, rem, FS) : start - rem / FS;
            const double d_true = (a_true(k) - e_true(k)) * CHIP;
            const double d_raw = d_true + white(rng);
            idx = mp_injection::next_epoch_index(have, idx, prev_e, e, T_CODE);
            have = true;
            prev_e = e;
            const double q = e - static_cast<double>(idx) * T_CODE;
            sm.add(e, idx, q + d_raw / CHIP);
            double r_hat = 0.0;
            if (sm.predict(idx, e, r_hat) && k >= 300 && !(k >= 1800 && k < 2000))
                {
                    const double d_used = (r_hat - q) * CHIP;
                    const double err = d_used - d_true;
                    se += err * err;
                    mx = std::max(mx, std::abs(err));
                    ++count;
                    if (k == N - 1)
                        {
                            // Noise-free bank at the true delay; refit at d_used.
                            std::vector<std::complex<float>> z;
                            for (double x : s) z.emplace_back(static_cast<std::complex<float>>(amp_ref * mp_injection::triangle(x - d_true)));
                            amp_rec = mp_injection::refit_at(z.data(), s, d_used, 0.25, mp_injection::triangle).amplitude;
                        }
                }
            // advance the loop: T_prn chosen so the next epoch lands on e_true(k+1)
            const double T_prn = (e_true(k + 1) - e_true(k)) * FS;
            const double K = T_prn + rem;
            const double len = std::floor(K);
            rem = K - len;
            start_samples += len;
        }
    ChainResult r{std::sqrt(se / std::max(count, 1)), mx, std::abs(std::abs(amp_rec) / std::abs(amp_ref) - 1.0),
        std::abs(std::arg(amp_rec / amp_ref))};
    if (print_blocks) std::printf("  chain: rms %.4f chip, max %.4f chip, |A| err %.4f, phase err %.4f rad (n=%d)\n", r.rms, r.max_abs, r.amp_err, r.phase_err, count);
    return r;
}

void test_u3_chain()
{
    std::printf("U3 delay truth (smoothing plus refit), with negative control\n");
    for (unsigned seed : {1U, 2U, 3U})
        {
            const auto r = run_chain(true, 0.0, seed, true);
            check(r.rms <= 0.01, "used-delay RMS error <= 0.01 chip (seed " + std::to_string(seed) + ")");
            check(r.max_abs <= 0.03, "used-delay max error <= 0.03 chip (seed " + std::to_string(seed) + ")");
            check(r.amp_err <= 0.01 && r.phase_err <= 0.01, "amplitude within 1 % and phase within 0.01 rad");
        }
    const auto step = run_chain(true, 0.05, 4U, true);
    check(step.rms <= 0.01 && step.max_abs <= 0.03, "LOS step of 0.05 chip settles within W (error outside 1.8-2.0 s)");
    const auto bad = run_chain(false, 0.0, 1U, true);
    check(bad.rms > 0.01, "U3n negative control: the wrong-sign epoch formula FAILS the RMS bound");
}

// ---------------------------------------------------------------- U4 fidelity
void test_u4_fidelity()
{
    std::printf("U4 echo fidelity on known synthetic input\n");
    const std::vector<double> knots{0.0, 0.023, 0.046, 0.069};
    struct Scene
    {
        std::vector<TestRay> rays;
        double t0;
        const char* name;
    };
    // The last scene places two rays to cancel at the prompt (coherent cancellation).
    const std::vector<Scene> scenes{
        {{{0.8, 0.5, 0.3, 2.1}, {1.2, 0.3, 1.7, -1.4}}, 0.0301, "ordinary, strong"},
        {{{0.8, 0.5, 0.3, 2.1}, {1.2, 0.3, 1.7, -1.4}}, 0.0225, "straddling, strong"},
        {{{0.6, 0.05, 2.0, 1.0}}, 0.0301, "weak fade"},
        {{{0.5, 0.4, 0.0, 0.0}, {0.5, 0.4, GNSS_PI, 0.0}}, 0.0301, "coherent cancellation"}};
    const std::vector<double> coords{-0.5, 0.0, 0.5};
    const std::complex<double> A(0.9, -0.4);
    const double d = 0.037;
    for (const auto& sc : scenes)
        {
            const auto c = make_channel(cir_text(5, knots, sc.rays));
            std::vector<mp_injection::Ray> rays;
            bool st = false;
            check(c.average(5, sc.t0, sc.t0 + 1e-3, CHIP, 0.5, 0.05, 1.0, rays, st), std::string("channel valid: ") + sc.name);
            mp_injection::Fit fit;
            fit.amplitude = A;
            fit.delay_chips = d;
            fit.residual = 0.0;
            fit.valid = true;
            std::vector<std::complex<float>> taps, pre;
            for (double x : coords) taps.emplace_back(static_cast<std::complex<float>>(A * mp_injection::triangle(x - d)));
            pre = taps;
            check(mp_injection::add_template(taps.data(), coords, fit, rays, mp_injection::triangle), std::string("added: ") + sc.name);
            double worst = 0.0;
            for (size_t i = 0; i < coords.size(); ++i)
                {
                    // independent reference: own triangle, analytic ray means, long double
                    std::complex<long double> ref{};
                    for (const auto& r : sc.rays)
                        {
                            const long double u = coords[i] - d - r.delay_chips;
                            const long double tri = std::max(0.0L, 1.0L - std::fabs(u));
                            ref += analytic_mean(knots, r, sc.t0, sc.t0 + 1e-3) * tri;
                        }
                    ref *= std::complex<long double>(A);
                    const auto delivered = std::complex<long double>(std::complex<double>(taps[i]) - std::complex<double>(pre[i]));
                    worst = std::max(worst, static_cast<double>(std::abs(delivered - ref)) / std::abs(A));
                }
            check(worst <= 1e-5, std::string("delivered == intended within 1e-5 of the LOS: ") + sc.name +
                                     " (" + std::to_string(worst) + ")");
        }
}
}  // namespace

int main()
{
    std::printf("O20 injector tests\n\n");
    test_u1_defaults();
    test_u2_average();
    test_u3_epoch_semantics();
    test_u3_chain();
    test_u4_fidelity();
    std::printf("\n%d checks, %d failures\n%s\n", g_checks, g_failures, g_failures == 0 ? "PASS" : "FAIL");
    return g_failures == 0 ? 0 : 1;
}
