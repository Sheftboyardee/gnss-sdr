/*!
 * \file mp_channel.h
 * \brief Versioned saved-channel adapter for additive baseline-relative echoes.
 * SPDX-License-Identifier: GPL-3.0-or-later
 */
#ifndef GNSS_SDR_MP_CHANNEL_H
#define GNSS_SDR_MP_CHANNEL_H

#include "mp_injection.h"
#include <fstream>
#include <map>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>

namespace mp_injection
{
// This is our adapter format, NOT a format defined by ITU. A pinned external
// generator must supply absolute path delays and fully phased complex gains.
class Channel
{
    struct Path
    {
        bool los;
        double delay_s;
        std::complex<double> gain;
    };
    using Paths = std::map<int, Path>;
    using History = std::map<double, Paths>;
    std::map<int, History> histories_;

public:
    void load(const std::string& filename, size_t max_rays)
    {
        std::ifstream stream(filename);
        if (!stream) throw std::invalid_argument("Cannot open mp_cir_file: " + filename);
        read(stream, max_rays);
    }

    void read(std::istream& stream, size_t max_rays)
    {
        std::map<int, History> histories;
        std::string line;
        // Phase includes propagation and differential Doppler; no extra rotation.
        std::getline(stream, line);
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line != "# gnss-sdr-cir-v1 absolute_delay_s absolute_complex_gain phase_complete recording_time_s")
            throw std::invalid_argument("mp_cir_file: missing/unsupported reference header");
        std::getline(stream, line);
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line != "time_s,prn,path_id,is_los,delay_s,gain_real,gain_imag")
            throw std::invalid_argument("mp_cir_file: invalid columns");
        std::tuple<int, double, int> previous{-1, -1.0, -1};
        while (std::getline(stream, line))
            {
                if (line.empty() || line == "\r") continue;
                if (std::count(line.begin(), line.end(), ',') != 6)
                    throw std::invalid_argument("mp_cir_file: invalid row");
                std::replace(line.begin(), line.end(), ',', ' ');
                std::istringstream row(line);
                double time, delay, re, im;
                int prn, id, los;
                if (!(row >> time >> prn >> id >> los >> delay >> re >> im))
                    throw std::invalid_argument("mp_cir_file: malformed numeric field");
                row >> std::ws;
                if (!row.eof() || !std::isfinite(time) || time < 0.0 || prn < 1 || prn > 32 ||
                    id < 0 || (los != 0 && los != 1) || !std::isfinite(delay) || delay < 0.0 ||
                    !finite({re, im}) || std::make_tuple(prn, time, id) <= previous)
                    throw std::invalid_argument("mp_cir_file: invalid/unsorted/duplicate row");
                previous = std::make_tuple(prn, time, id);
                histories[prn][time].emplace(id, Path{los == 1, delay, {re, im}});
            }
        if (histories.empty()) throw std::invalid_argument("mp_cir_file: empty channel");
        for (const auto& prn : histories)
            {
                if (prn.second.size() < 2) throw std::invalid_argument("mp_cir_file: need two epochs per PRN");
                for (const auto& epoch : prn.second)
                    {
                        size_t los_count = 0;
                        double los_delay = 0.0;
                        for (const auto& path : epoch.second)
                            if (path.second.los) { ++los_count; los_delay = path.second.delay_s; }
                        if (los_count != 1 || epoch.second.size() - 1 > max_rays)
                            throw std::invalid_argument("mp_cir_file: LOS count or ray limit");
                        for (const auto& path : epoch.second)
                            if (path.second.delay_s < los_delay)
                                throw std::invalid_argument("mp_cir_file: negative excess delay");
                    }
            }
        histories_ = std::move(histories);
    }

    // Linear interpolation of complex Cartesian gains and delays. A topology
    // change, gap, absent PRN, EOF, or weak LOS suspends; no stale-channel hold.
    // Birth/death intervals need explicit zero-gain endpoint rows with stable IDs.
    bool sample(int prn, double time, double chip_rate, double los_floor,
        double max_gap, double scale, std::vector<Ray>& rays, double half_interval = 0.0) const
    {
        rays.clear();
        if (!std::isfinite(time) || !std::isfinite(chip_rate) || chip_rate <= 0.0 ||
            !std::isfinite(los_floor) || los_floor <= 0.0 || !std::isfinite(max_gap) || max_gap <= 0.0 ||
            !std::isfinite(scale) || scale < 0.0) return false;
        const auto found = histories_.find(prn);
        if (found == histories_.end()) return false;
        const auto& history = found->second;
        if (time < history.begin()->first || time > history.rbegin()->first) return false;
        auto hi = history.upper_bound(time);
        if (hi == history.end()) hi = std::prev(history.end());
        if (hi == history.begin()) return false;
        const auto lo = std::prev(hi);
        const double dt = hi->first - lo->first;
        if (!std::isfinite(half_interval) || half_interval < 0.0 ||
            time - half_interval < lo->first || time + half_interval > hi->first ||
            dt > max_gap || lo->second.size() != hi->second.size()) return false;
        const double u = (time - lo->first) / dt;
        Paths paths;
        int los_id = -1;
        for (const auto& entry : lo->second)
            {
                const auto b = hi->second.find(entry.first);
                if (b == hi->second.end() || b->second.los != entry.second.los) return false;
                const auto& a = entry.second;
                const auto dg = b->second.gain - a.gain;
                if (a.los)
                    {
                        // Reject even a hidden zero crossing between valid LOS endpoints.
                        const double v = std::norm(dg) == 0.0 ? 0.0 :
                            std::max(0.0, std::min(1.0, -std::real(std::conj(dg) * a.gain) / std::norm(dg)));
                        if (std::abs(a.gain + v * dg) < los_floor) return false;
                        los_id = entry.first;
                    }
                paths.emplace(entry.first, Path{a.los, (1.0-u)*a.delay_s + u*b->second.delay_s,
                    (1.0-u)*a.gain + u*b->second.gain});
            }
        if (los_id < 0) return false;
        const auto& los = paths.at(los_id);
        for (const auto& entry : paths)
            if (!entry.second.los)
                {
                    Ray ray{(entry.second.delay_s - los.delay_s) * chip_rate, scale * entry.second.gain / los.gain, entry.first};
                    if (!std::isfinite(ray.delay_chips) || ray.delay_chips < 0.0 || !finite(ray.gain)) return false;
                    rays.push_back(ray);
                }
        return true;
    }
};
} // namespace mp_injection
#endif
