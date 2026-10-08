/*!
 * \file test_mp_injection.cc
 * \brief Fixed-input unit test for the correlator-level multipath injector.
 *
 * Standalone: no CMake, no GNU Radio, no recording. Build and run with
 *
 *   g++ -std=c++17 -O2 \
 *       -I src/algorithms/tracking/libs \
 *       -I src/core/system_parameters \
 *       mp_injection_test/test_mp_injection.cc -o /tmp/test_mp_injection
 *   /tmp/test_mp_injection
 *
 * from the repository root. Exit status 0 = all tests passed.
 *
 * WHAT THIS IS FOR
 * ----------------
 * This is the PRIMARY test of the injector's phase behaviour. The end-to-end
 * alternative -- inject into a 40 GB recording and look for the code bias to
 * change sign when mp_phase_rad goes 0 -> pi -- cannot work, because the DLL
 * uses the noncoherent envelope discriminator and the tracked bias depends on
 * cos(theta), not on theta oddly (see mp_injection.h). Here the loop, the
 * discriminator, PVT and the row censoring are all out of the way, so
 * a(phi + pi) == -a(phi) is directly assertable.
 */

#include "mp_injection.h"
#include "mp_channel.h"
#include <random>
#include <sstream>
#include <cstring>
#include <algorithm>
#include <complex>
#include <cstdio>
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

// Relative tolerance. The two sides are computed by independent calls to
// std::polar and narrowed to float, so exact equality is not expected; anything
// near float epsilon is agreement.
bool close(const std::complex<float>& a, const std::complex<float>& b, float tol = 1e-5F)
{
    const float scale = std::max({std::abs(a), std::abs(b), 1.0F});
    return std::abs(a - b) <= tol * scale;
}

const std::vector<int32_t> kPrns = {3, 6, 7, 10, 13, 16, 19, 23};
}  // namespace


// 1. The property the whole phase question turns on: adding pi to the
//    configured phase negates the ray weight, for every PRN, amplitude, fading
//    rate and time. If this passes, mp_phase_rad IS acting as a phase on the
//    complex amplitude and there is no injector defect to look for.
void test_pi_negates_weight()
{
    std::printf("[1] a(phi + pi) == -a(phi)\n");
    const double kPi = GNSS_PI;
    for (int32_t prn : kPrns)
        {
            for (double amp : {0.1, 0.5, 0.891})
                {
                    for (double fd : {0.0, 0.1, 2.0})
                        {
                            for (double t : {0.0, 120.0, 437.5})
                                {
                                    for (double phi : {0.0, 0.7, -1.3})
                                        {
                                            const auto a0 = mp_injection::ray_weight(amp, phi, fd, prn, t);
                                            const auto a1 = mp_injection::ray_weight(amp, phi + kPi, fd, prn, t);
                                            check(close(a0, -a1),
                                                std::string("prn=") + std::to_string(prn) +
                                                    " amp=" + std::to_string(amp) +
                                                    " fd=" + std::to_string(fd) +
                                                    " t=" + std::to_string(t) +
                                                    " phi=" + std::to_string(phi));
                                        }
                                }
                        }
                }
        }
}


// 2. The same property after the combine step: the INJECTED CONTRIBUTION at
//    every base tap must negate. This is what the discriminator actually sees,
//    and it is the step where a real-valued cast or a dropped weight would show
//    up even if ray_weight itself were correct.
void test_pi_negates_injected_contribution()
{
    std::printf("[2] injected contribution negates at every tap\n");
    const double kPi = GNSS_PI;
    const int32_t n_base = 3;    // E, P, L for GPS_L1_CA_DLL_PLL_Tracking
    const int32_t num_rays = 2;  // two rays, to catch a loop-index error

    // Arbitrary but fixed correlator outputs: base taps then per-ray echo taps.
    const std::vector<std::complex<float>> base_state = {
        {1.00F, 0.20F}, {1.40F, -0.10F}, {0.95F, 0.05F},   // base E, P, L
        {0.30F, 0.11F}, {0.42F, -0.07F}, {0.28F, 0.02F},   // ray 0 echo taps
        {0.12F, -0.04F}, {0.17F, 0.09F}, {0.10F, 0.01F}};  // ray 1 echo taps

    const std::vector<double> amp = {0.5, 0.25};
    const std::vector<double> fd = {0.0, 2.0};

    for (int32_t prn : kPrns)
        {
            for (double t : {0.0, 150.0})
                {
                    std::vector<double> ph0 = {0.0, 0.4};
                    std::vector<double> ph1 = {kPi, 0.4 + kPi};

                    auto a = base_state;
                    auto b = base_state;
                    mp_injection::combine(a.data(), n_base, num_rays, amp, ph0, fd, prn, t);
                    mp_injection::combine(b.data(), n_base, num_rays, amp, ph1, fd, prn, t);

                    for (int32_t i = 0; i < n_base; i++)
                        {
                            const auto inj_a = a[i] - base_state[i];
                            const auto inj_b = b[i] - base_state[i];
                            check(close(inj_a, -inj_b),
                                std::string("tap ") + std::to_string(i) +
                                    " prn=" + std::to_string(prn) +
                                    " t=" + std::to_string(t));
                        }
                }
        }
}


// 3. The echo taps themselves must be untouched, and the base taps must change.
//    Guards against combine() writing to the wrong half of the buffer, and
//    against an injector that silently does nothing.
void test_combine_touches_only_base_taps()
{
    std::printf("[3] combine writes base taps only, and does change them\n");
    const int32_t n_base = 3;
    const int32_t num_rays = 1;
    std::vector<std::complex<float>> v = {
        {1.0F, 0.0F}, {1.5F, 0.0F}, {1.0F, 0.0F}, {0.3F, 0.0F}, {0.4F, 0.0F}, {0.3F, 0.0F}};
    const auto before = v;
    mp_injection::combine(v.data(), n_base, num_rays, {0.5}, {0.0}, {0.0}, 13, 200.0);

    for (int32_t i = n_base; i < n_base * (1 + num_rays); i++)
        {
            check(v[i] == before[i], "echo tap " + std::to_string(i) + " was modified");
        }
    bool any_changed = false;
    for (int32_t i = 0; i < n_base; i++)
        {
            if (!close(v[i], before[i])) any_changed = true;
        }
    check(any_changed, "no base tap changed - injection is inert");
}


// 4. prn_phase is deterministic and is ADDED to the configured phase.
//    Cancelling it must leave a purely real, positive weight - the only way to
//    obtain a genuinely in-phase echo on a chosen satellite, which is what a
//    controlled tracking test needs.
void test_prn_phase_is_a_deterministic_offset()
{
    std::printf("[4] prn_phase in range, distinct per PRN, additive, cancellable\n");
    std::vector<double> seen;
    for (int32_t prn : kPrns)
        {
            const double th = mp_injection::prn_phase_rad(prn);
            check(th >= 0.0 && th < TWO_PI,
                "prn_phase out of [0, 2pi) for PRN " + std::to_string(prn));
            for (double other : seen)
                {
                    check(std::abs(th - other) > 1e-9,
                        "two PRNs share a phase offset - decorrelation is degenerate");
                }
            seen.push_back(th);

            // Cancelling the offset is the only way to get a genuinely in-phase
            // echo on a chosen satellite, which is what a controlled
            // single-PRN tracking test needs.
            const auto w = mp_injection::ray_weight(0.5, -th, 0.0, prn, 0.0);
            check(std::abs(w.imag()) < 1e-6F && w.real() > 0.0F,
                "cancelling prn_phase did not give a real positive weight for PRN " +
                    std::to_string(prn));
        }
}


// 5. With fd = 0 the weight must not depend on time. A static ray is what the
//    error-envelope measurement assumes; if this fails, every Stage 0 point is
//    measuring something time-varying.
void test_static_ray_is_time_invariant()
{
    std::printf("[5] fd=0 weight is time invariant\n");
    for (int32_t prn : kPrns)
        {
            const auto w0 = mp_injection::ray_weight(0.5, 0.0, 0.0, prn, 0.0);
            const auto w1 = mp_injection::ray_weight(0.5, 0.0, 0.0, prn, 439.9);
            check(close(w0, w1), "PRN " + std::to_string(prn) + " drifts with fd=0");
        }
}


// 6. A quadrature weight must survive the actual combine multiply. Merely
//    testing pi inversion would also pass if combine discarded its imaginary part.
void test_combine_preserves_quadrature()
{
    std::printf("[6] combine preserves an imaginary ray weight\n");
    for (int32_t prn : kPrns)
        {
            const double phase = -mp_injection::prn_phase_rad(prn) + GNSS_PI / 2.0;
            std::vector<std::complex<float>> taps = {
                {1.0F, 0.25F}, {2.0F, -0.5F}, {3.0F, 0.75F},
                {1.0F, 0.0F}, {1.0F, 0.0F}, {1.0F, 0.0F}};
            const auto before = taps;
            mp_injection::combine(taps.data(), 3, 1, {0.5}, {phase}, {0.0}, prn, 0.0);
            for (int32_t i = 0; i < 3; i++)
                {
                    check(close(taps[i] - before[i], {0.0F, 0.5F}),
                        "quadrature contribution at tap " + std::to_string(i) +
                            " PRN " + std::to_string(prn));
                }
        }
}


// 7. Activate each ray separately with distinct complex echo taps. Expected
//    outputs are explicit constants, independent of the helper's indexing logic.
void test_combine_selects_each_ray_and_tap()
{
    std::printf("[7] combine selects the correct ray and tap\n");
    const int32_t prn = 13;
    const double phase = -mp_injection::prn_phase_rad(prn);
    const std::vector<std::complex<float>> before = {
        {1.0F, 1.0F}, {2.0F, 2.0F}, {3.0F, 3.0F},
        {2.0F, 4.0F}, {6.0F, 8.0F}, {10.0F, 12.0F},
        {-4.0F, 8.0F}, {-12.0F, 16.0F}, {-20.0F, 24.0F}};
    const std::vector<std::vector<double>> amplitudes = {{0.5, 0.0}, {0.0, 0.25}};
    const std::vector<std::vector<std::complex<float>>> expected = {
        {{2.0F, 3.0F}, {5.0F, 6.0F}, {8.0F, 9.0F}},
        {{0.0F, 3.0F}, {-1.0F, 6.0F}, {-2.0F, 9.0F}}};
    for (int32_t ray = 0; ray < 2; ray++)
        {
            auto taps = before;
            mp_injection::combine(taps.data(), 3, 2, amplitudes[ray],
                {phase, phase}, {0.0, 0.0}, prn, 0.0);
            for (int32_t i = 0; i < 3; i++)
                {
                    check(close(taps[i], expected[ray][i]),
                        "active ray " + std::to_string(ray) + " tap " + std::to_string(i));
                }
            for (int32_t i = 3; i < 9; i++)
                {
                    check(taps[i] == before[i],
                        "active ray " + std::to_string(ray) + " modified echo tap " + std::to_string(i));
                }
        }
}


// 8. One hertz must rotate by a quarter turn in 0.25 seconds. These explicit
//    weights catch an ignored Doppler term, wrong sign, or missing 2*pi factor.
void test_doppler_rotates_weight()
{
    std::printf("[8] fd=1 Hz rotates the weight through known phases\n");
    const std::vector<double> times = {0.0, 0.25, 0.5};
    const std::vector<std::complex<float>> expected = {
        {0.5F, 0.0F}, {0.0F, 0.5F}, {-0.5F, 0.0F}};
    for (int32_t prn : kPrns)
        {
            const double phase = -mp_injection::prn_phase_rad(prn);
            for (int32_t i = 0; i < 3; i++)
                {
                    const auto weight = mp_injection::ray_weight(0.5, phase, 1.0, prn, times[i]);
                    check(close(weight, expected[i]),
                        "Doppler weight PRN " + std::to_string(prn) + " t=" + std::to_string(times[i]));
                }
        }
}


// Reference table, for cross-checking envelope.phase_response in the analysis
// repo. Not an assertion - a printout, so the two implementations of
// prn_phase can be compared by eye.
void print_prn_phase_table()
{
    std::printf("\nper-PRN effective phase at mp_phase_rad = 0\n");
    std::printf("  PRN   phase[deg]   cos\n");
    for (int32_t prn : kPrns)
        {
            const double th = mp_injection::prn_phase_rad(prn);
            std::printf("  %3d   %8.2f   %+6.3f\n", prn, th * 180.0 / GNSS_PI, std::cos(th));
        }
    std::printf("  (PRNs with cos ~ 0 are near quadrature: a pi flip has the\n"
                "   least to act on there, so they are the natural control in\n"
                "   any tracking-level phase comparison.)\n");
}



void test_template_fit_and_echo()
{
    std::printf("[9] complex LS, displaced peaks, sign, no-op and guards\n");
    const auto grid = mp_injection::estimation_coordinates();
    const std::complex<double> amplitude(100.0, 20.0);
    std::vector<std::complex<float>> z(grid.size());
    for (double center : {-0.6, -0.125, 0.0, 0.35, 0.6})
        {
            for (size_t i = 0; i < grid.size(); ++i)
                z[i] = static_cast<std::complex<float>>(amplitude * mp_injection::triangle(grid[i] - center));
            const auto fit = mp_injection::fit_triangle(z.data(), grid, 0.01, false, 0.0, 0.1);
            check(fit.valid && close(static_cast<std::complex<float>>(fit.amplitude), {100.0F,20.0F}), "recover complex A");
            check(std::abs(fit.delay_chips - center) < 1e-9, "recover displaced baseline peak");
            check(!mp_injection::fit_triangle(z.data(), grid, 0.01, true, center+0.2, 0.1).valid, "continuity violation rejected");
            const std::vector<double> coords = {center-0.25, center, center+0.25};
            std::vector<std::complex<float>> out = {{7,3},{11,-2},{8,4}};
            const auto before = out;
            check(mp_injection::add_template(out.data(), coords, fit, {{0.25,{0.5,0.0}}}, mp_injection::triangle), "valid echo added");
            check(close(out[0]-before[0], {25,5}) && close(out[1]-before[1], {37.5F,7.5F}) &&
                close(out[2]-before[2], {50,10}), "positive delay moves echo to larger mathematical delay");
            out = before;
            check(mp_injection::add_template(out.data(), coords, fit, {{0.25,{0,0}}}, mp_injection::triangle) &&
                std::memcmp(out.data(),before.data(),out.size()*sizeof(out[0])) == 0, "zero gain bit-exact no-op");
            check(!mp_injection::add_template(out.data(), coords, fit, {{-0.25,{1,0}}}, mp_injection::triangle) &&
                out == before, "negative excess delay rejected atomically");
            check(!mp_injection::add_template(out.data(), coords, fit, {{0,{1e300,0}}}, mp_injection::triangle) &&
                out == before, "overflow rejected atomically");
        }
    // Generic complex response makes omission of conjugation observable.
    const auto complex_response = [](double x) { return mp_injection::triangle(x) * std::polar(1.0, 2.0*x); };
    for (size_t i = 0; i < grid.size(); ++i) z[i] = static_cast<std::complex<float>>(amplitude * complex_response(grid[i]));
    check(close(static_cast<std::complex<float>>(mp_injection::fit_amplitude(z.data(),grid,0.0,complex_response).amplitude),
        {100,20}), "LS preserves complex-template conjugation");
    check(!mp_injection::fit_amplitude(z.data(),grid,10.0,mp_injection::triangle).valid, "zero template energy rejected");
    z[0] = {std::numeric_limits<float>::quiet_NaN(),0};
    check(!mp_injection::fit_triangle(z.data(),grid,0.5,false,0,0.1).valid, "NaN rejected");
    std::fill(z.begin(), z.end(), std::complex<float>{});
    check(!mp_injection::fit_triangle(z.data(),grid,0.5,false,0,0.1).valid, "zero signal rejected");
    for (size_t i=0;i<grid.size();++i) z[i]=static_cast<std::complex<float>>(amplitude*mp_injection::triangle(grid[i]-0.9));
    check(!mp_injection::fit_triangle(z.data(),grid,0.5,false,0,0.1).valid, "peak outside search window rejected");
    std::fill(z.begin(), z.end(), std::complex<float>{1,0});
    check(!mp_injection::fit_triangle(z.data(),grid,0.1,false,0,0.1).valid, "template mismatch rejected");
    check(mp_injection::delay_coordinate(-0.5,2.0)==0.25, "replica sign and samples/chip boundary");
    const double cancel = -mp_injection::prn_phase_rad(3);
    check(std::abs(mp_injection::manual_weight(0.5,cancel,0,3,10,0.02)-std::complex<double>(0.5,0))<1e-12, "static manual gain");
    check(std::abs(mp_injection::manual_weight(1,cancel,50,3,0.01,0.02))<1e-12, "full Doppler turn cancels during integration");
    // Independent numerical time integration checks midpoint, sign and sinc.
    for (double duration : {0.001,0.004,0.02})
        {
            std::complex<double> numerical{};
            const int count=10000;
            for(int n=0;n<count;++n)
                numerical += std::polar(0.7, 0.4 + TWO_PI*17.0*(2.0+(n+0.5)*duration/count));
            numerical /= count;
            check(std::abs(numerical-mp_injection::manual_weight(0.7,cancel+0.4,17,3,2.0+duration/2,duration))<1e-8,
                "manual Doppler agrees with integrated clean phasor");
        }
}

void test_correlated_noise()
{
    std::printf("[10] correlated-noise amplitude uncertainty\n");
    const auto grid=mp_injection::estimation_coordinates();
    std::mt19937 rng(6201);
    std::normal_distribution<double> normal;
    std::vector<std::complex<float>> z(grid.size());
    double rsum=0, energy=0;
    for(double x:grid) { rsum+=mp_injection::triangle(x).real(); energy+=std::norm(mp_injection::triangle(x)); }
    std::complex<double> mean{};
    double error=0;
    const int trials=5000;
    for(int k=0;k<trials;++k)
        {
            const std::complex<double> common(normal(rng),normal(rng));
            for(size_t i=0;i<grid.size();++i)
                z[i]=static_cast<std::complex<float>>(std::complex<double>(100,20)*mp_injection::triangle(grid[i])+
                    common+std::complex<double>(normal(rng),normal(rng)));
            const auto fit=mp_injection::fit_amplitude(z.data(),grid,0,mp_injection::triangle);
            mean+=fit.amplitude-std::complex<double>(100,20);
            error+=std::norm(fit.amplitude-std::complex<double>(100,20));
        }
    mean/=trials; error/=trials;
    const double expected=2.0*(1.0/energy+rsum*rsum/(energy*energy));
    check(std::abs(mean)<0.1, "OLS amplitude is unbiased for centered correlated noise");
    check(std::abs(error/expected-1)<0.08, "OLS variance includes common correlated noise");
    std::printf("  amplitude MSE %.6f, theoretical %.6f; echo uncertainty scales by |a R|^2\n",error,expected);
}

std::string cir_header()
{
    return "# gnss-sdr-cir-v1 absolute_delay_s absolute_complex_gain phase_complete recording_time_s\n"
           "time_s,prn,path_id,is_los,delay_s,gain_real,gain_imag\n";
}

void test_channel_adapter()
{
    std::printf("[11] saved channel validation, interpolation and LOS gating\n");
    mp_injection::Channel channel;
    const std::string data=cir_header()+
        "0,3,0,1,0.001,2,0\n0,3,1,0,0.001001,0,1\n"
        "0.1,3,0,1,0.001,2,0\n0.1,3,1,0,0.001001,0,3\n";
    std::istringstream input(data); channel.read(input,1);
    std::vector<mp_injection::Ray> rays;
    check(channel.sample(3,0.05,1023000,1e-6,0.11,1,rays) && rays.size()==1, "exclude LOS and interpolate PRN paths");
    check(std::abs(rays[0].delay_chips-1.023)<1e-10 && std::abs(rays[0].gain-std::complex<double>(0,1))<1e-10,
        "seconds-to-chips and full complex echo/LOS ratio, no extra PRN phase");
    check(channel.sample(3,0.05,1023000,1e-6,0.11,2,rays) && std::abs(rays[0].gain-std::complex<double>(0,2))<1e-10, "fixed realization scale");
    check(!channel.sample(4,0.05,1023000,1e-6,0.11,1,rays), "missing PRN suspends");
    check(!channel.sample(3,0.11,1023000,1e-6,0.11,1,rays), "EOF suspends");
    check(!channel.sample(3,-0.01,1023000,1e-6,0.11,1,rays), "before coverage suspends");
    check(!channel.sample(3,0.05,1023000,1e-6,0.01,1,rays), "gap suspends");
    check(!channel.sample(3,0.05,1023000,3,0.11,1,rays), "weak LOS suspends");
    check(!channel.sample(3,0.05,1023000,1e-6,0.11,1,rays,0.06), "whole integration must have coverage");
    const auto rejects = [](const std::string& contents, size_t max_rays) {
        try { mp_injection::Channel c; std::istringstream in(contents); c.read(in,max_rays); return false; }
        catch(const std::invalid_argument&) { return true; }
    };
    check(rejects(data,0), "ray limit enforced");
    check(rejects("wrong header\n",1), "reference header required");
    check(rejects(cir_header()+"0,3,0,1,0,1,0\n0,3,0,1,0,1,0\n",1), "duplicate row rejected");
    check(rejects(cir_header()+"0,3,0,1,0.1,1,0\n0,3,1,0,0,1,0\n0.1,3,0,1,0,1,0\n",1), "negative excess delay rejected");
    check(rejects(cir_header()+"0,3,0,0,0,1,0\n0.1,3,0,0,0,1,0\n",1), "LOS designation required");
    std::istringstream crossing(cir_header()+"0,3,0,1,0,1,0\n0.1,3,0,1,0,-1,0\n");
    channel.read(crossing,1);
    check(!channel.sample(3,0.01,1023000,1e-6,0.11,1,rays), "hidden LOS zero crossing invalidates segment");
    std::istringstream born(cir_header()+"0,3,0,1,0,1,0\n0.1,3,0,1,0,1,0\n0.1,3,1,0,0.000001,1,0\n");
    channel.read(born,1);
    check(!channel.sample(3,0.05,1023000,1e-6,0.11,1,rays), "implicit path birth suspends; explicit zero endpoint required");
}

// Independently synthesize a clean periodic GPS C/A waveform and correlate its
// delayed copy with the scalar floor-index convention used by the real resampler.
// Ideal triangle mismatch includes the finite C/A code sidelobe and sampling.
void test_clean_code_correlations()
{
    std::printf("[12] clean sampled C/A echoes versus ideal triangle\n");
    std::vector<int> code;
    int g1[10],g2[10]; std::fill(g1,g1+10,1); std::fill(g2,g2+10,1);
    for(int k=0;k<1023;++k)
        {
            code.push_back((g1[9]^g2[1]^g2[5]) ? -1 : 1);
            const int f1=g1[2]^g1[9], f2=g2[1]^g2[2]^g2[5]^g2[7]^g2[8]^g2[9];
            for(int j=9;j>0;--j) {g1[j]=g1[j-1];g2[j]=g2[j-1];}
            g1[0]=f1;g2[0]=f2;
        }
    const auto chip = [&](double t) { int i=static_cast<int>(std::floor(t))%1023; if(i<0)i+=1023; return code[i]; };
    for(double delay:{-0.3,0.0,0.3,0.75})
        for(double shift:{-0.5,-0.25,0.0,0.25,0.5})
            {
                double corr=0;
                const int count=1023*200;
                for(int n=0;n<count;++n)
                    {const double t=(n+0.5)/200.0; corr+=chip(t-delay)*chip(t+shift);}
                corr/=count;
                const double model=mp_injection::triangle(mp_injection::delay_coordinate(shift,1)-delay).real();
                check(std::abs(corr-model)<0.003, "sampled C/A correlation delay sign and triangle tolerance");
                for(double phase:{0.0,GNSS_PI/2,GNSS_PI})
                    check(std::abs(std::polar(0.5,phase)*corr-std::polar(0.5,phase)*model)<0.002,
                        "constructive/quadrature/destructive clean echo");
            }
}

int main()
{
    std::printf("multipath injector, fixed-input tests\n\n");
    test_pi_negates_weight();
    test_pi_negates_injected_contribution();
    test_combine_touches_only_base_taps();
    test_prn_phase_is_a_deterministic_offset();
    test_static_ray_is_time_invariant();
    test_combine_preserves_quadrature();
    test_combine_selects_each_ray_and_tap();
    test_doppler_rotates_weight();
    test_template_fit_and_echo();
    test_correlated_noise();
    test_channel_adapter();
    test_clean_code_correlations();
    print_prn_phase_table();

    std::printf("\n%d checks, %d failures\n", g_checks, g_failures);
    if (g_failures == 0)
        {
            std::printf("PASS - fixed-input legacy, template, and channel checks passed.\n"
                        "Receiver-level validation remains separate.\n");
        }
    else
        {
            std::printf("FAIL - fixed-input checks failed; see above.\n");
        }
    return g_failures == 0 ? 0 : 1;
}
