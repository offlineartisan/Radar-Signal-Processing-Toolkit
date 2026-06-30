#include <gtest/gtest.h>
#include "../include/cfar.hpp"

using namespace radar_toolkit;

namespace {
std::vector<double> profile_with_spike(std::size_t size, std::size_t spike_idx, double spike_val,
                                        double noise_floor = 1.0) {
    std::vector<double> profile(size, noise_floor);
    profile[spike_idx] = spike_val;
    return profile;
}
} // namespace

TEST(Cfar, DetectsObviousSpike) {
    auto profile = profile_with_spike(64, 32, 100.0);
    CfarParameters params;
    params.num_guard_cells = 2;
    params.num_training_cells = 8;
    params.pfa = 1e-3;
    CfarDetector cfar(params);

    auto detections = cfar.detect(profile);
    ASSERT_FALSE(detections.empty());
    bool found = false;
    for (const auto& d : detections) {
        if (d.range_index == 32) found = true;
    }
    EXPECT_TRUE(found);
}

TEST(Cfar, FlatNoiseProducesNoDetections) {
    std::vector<double> profile(64, 1.0);
    CfarParameters params;
    params.pfa = 1e-3;
    CfarDetector cfar(params);
    auto detections = cfar.detect(profile);
    EXPECT_TRUE(detections.empty());
}

TEST(Cfar, OrderStatisticDetectsSpikeNearClutterEdge) {
    // Step change in clutter floor partway through; OS-CFAR should
    // remain robust where CA-CFAR is prone to masking/false alarms.
    std::vector<double> profile(80, 1.0);
    for (std::size_t i = 40; i < 80; ++i) profile[i] = 5.0; // clutter edge
    profile[60] = 50.0; // target embedded in higher-clutter region

    CfarParameters params;
    params.method = CfarMethod::OrderStatistic;
    params.os_rank_percentile = 75;
    params.num_guard_cells = 2;
    params.num_training_cells = 10;
    params.pfa = 1e-3;
    CfarDetector cfar(params);

    auto detections = cfar.detect(profile);
    bool found = false;
    for (const auto& d : detections) if (d.range_index == 60) found = true;
    EXPECT_TRUE(found);
}

TEST(Cfar, EmptyProfileReturnsNoDetections) {
    CfarDetector cfar;
    EXPECT_TRUE(cfar.detect({}).empty());
}

TEST(Cfar, RangeMetersScaledByResolution) {
    auto profile = profile_with_spike(64, 32, 100.0);
    CfarDetector cfar;
    auto detections = cfar.detect(profile, 5.0);
    ASSERT_FALSE(detections.empty());
    for (const auto& d : detections) {
        EXPECT_DOUBLE_EQ(d.range_m, d.range_index * 5.0);
    }
}
