#pragma once

#include "types.hpp"

namespace radar_toolkit {

enum class CfarMethod {
    CellAveraging,
    OrderStatistic,
    GreatestOf,
    SmallestOf
};

struct CfarParameters {
    int num_guard_cells = 2;
    int num_training_cells = 8;
    double pfa = 1e-4;          // probability of false alarm
    CfarMethod method = CfarMethod::CellAveraging;
    int os_rank_percentile = 75;
};

/*
* CFAR (Constant False Alarm Rate) detection.
*   - Cell Averaging (CA-CFAR)
*   - Greatest of (GO-CFAR)
*   - Smallest of (SO-CFAR)
*/

class CfarDetector {
public:
    CfarDetector(CfarParameters params = {});

    [[nodiscard]] std::vector<Detection> detect(const std::vector<double>& range_profile,
                                                  double range_resolution_m = 1.0) const;


    [[nodiscard]] const CfarParameters& parameters() const noexcept { return params_; }
    void set_parameters(CfarParameters params) { params_ = params; }

private:
    CfarParameters params_;
    [[nodiscard]] double threshold_factor(int num_training) const;
};

}