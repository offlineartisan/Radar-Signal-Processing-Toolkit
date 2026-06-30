#include "../include/cfar.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace radar_toolkit {

CfarDetector::CfarDetector(CfarParameters params) : params_(params) {}

double CfarDetector::threshold_factor(int num_training) const {
    // Alpha derived from the desired Pfa for cell-averaging CFAR over
    // exponentially-distributed (Swerling I / power) noise:
    //   alpha = N * (Pfa^(-1/N) - 1)
    if (num_training <= 0) return 1.0;
    const double n = static_cast<double>(num_training);
    return n * (std::pow(params_.pfa, -1.0 / n) - 1.0);
}

std::vector<Detection> CfarDetector::detect(const std::vector<double>& range_profile,
                                             double range_resolution_m) const {
    std::vector<Detection> detections;
    const int n = static_cast<int>(range_profile.size());
    const int g = params_.num_guard_cells;
    const int t = params_.num_training_cells;
    const int window = g + t;

    if (n == 0 || t <= 0) return detections;

    const double alpha = threshold_factor(t);

    for (int cut = window; cut < n - window; ++cut) {
        std::vector<double> leading, lagging;
        leading.reserve(t);
        lagging.reserve(t);
        for (int k = 1; k <= t; ++k) {
            lagging.push_back(range_profile[cut - g - k]);
            leading.push_back(range_profile[cut + g + k]);
        }

        double noise_estimate = 0.0;
        switch (params_.method) {
            case CfarMethod::CellAveraging: {
                double sum = 0.0;
                for (double v : leading) sum += v;
                for (double v : lagging) sum += v;
                noise_estimate = sum / static_cast<double>(leading.size() + lagging.size());
                break;
            }
            case CfarMethod::GreatestOf: {
                double lead_mean = std::accumulate(leading.begin(), leading.end(), 0.0) / leading.size();
                double lag_mean = std::accumulate(lagging.begin(), lagging.end(), 0.0) / lagging.size();
                noise_estimate = std::max(lead_mean, lag_mean);
                break;
            }
            case CfarMethod::SmallestOf: {
                double lead_mean = std::accumulate(leading.begin(), leading.end(), 0.0) / leading.size();
                double lag_mean = std::accumulate(lagging.begin(), lagging.end(), 0.0) / lagging.size();
                noise_estimate = std::min(lead_mean, lag_mean);
                break;
            }
            case CfarMethod::OrderStatistic: {
                std::vector<double> all;
                all.reserve(leading.size() + lagging.size());
                all.insert(all.end(), leading.begin(), leading.end());
                all.insert(all.end(), lagging.begin(), lagging.end());
                std::sort(all.begin(), all.end());
                int rank = static_cast<int>(
                    std::clamp(params_.os_rank_percentile, 0, 100) / 100.0 * (all.size() - 1));
                noise_estimate = all[static_cast<std::size_t>(rank)];
                break;
            }
        }

        const double threshold = alpha * noise_estimate;
        const double cell_value = range_profile[cut];
        if (cell_value > threshold) {
            Detection d;
            d.range_index = static_cast<std::size_t>(cut);
            d.range_m = cut * range_resolution_m;
            d.amplitude = cell_value;
            d.threshold = threshold;
            detections.push_back(d);
        }
    }
    return detections;
}

} // namespace radar_toolkit
