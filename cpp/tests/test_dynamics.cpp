// Author: A Taylor | Purpose: GoogleTest suite for dynamics module | Ref: Vallado/Curtis
/**
 * @file test_dynamics.cpp
 * @brief GoogleTest suite for hohmann_het::dynamics.
 *
 * Validates Keplerian dynamics against known LEO-to-GEO benchmark values
 * (Vallado, Table 6-1) and verifies cross-language parity constants.
 * Precision requirement: all core values within 1e-6 of reference.
 *
 * @author A Taylor
 */

#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "hohmann_het/dynamics.hpp"

using namespace hohmann_het;
using namespace hohmann_het::constants;

// ---------------------------------------------------------------------------
// Constants
// ---------------------------------------------------------------------------
static constexpr double TOL         = 1e-6;
static constexpr double LEO_ALT     = 400.0;
static constexpr double GEO_ALT     = 35786.0;
static constexpr double R1_REF      = R_EARTH + LEO_ALT;    // 6778.137
static constexpr double R2_REF      = R_EARTH + GEO_ALT;    // 42164.137
static constexpr double A_REF       = (R1_REF + R2_REF) / 2.0;

// ---------------------------------------------------------------------------
// Reference implementation (same formula as source, for parity checks)
// ---------------------------------------------------------------------------
struct RefResult { double dv1, dv2, total, tof; };

static RefResult ref_hohmann(double h1, double h2)
{
    const double r1  = R_EARTH + h1;
    const double r2  = R_EARTH + h2;
    const double a   = (r1 + r2) * 0.5;
    const double mua = MU / a;
    const double vc1 = std::sqrt(MU / r1);
    const double vc2 = std::sqrt(MU / r2);
    const double vt1 = std::sqrt(2.0 * MU / r1 - mua);
    const double vt2 = std::sqrt(2.0 * MU / r2 - mua);
    return { vt1 - vc1, vc2 - vt2, (vt1 - vc1) + (vc2 - vt2),
             PI * a * std::sqrt(a / MU) };
}

// ---------------------------------------------------------------------------
// Fixture
// ---------------------------------------------------------------------------
class DynamicsTest : public ::testing::Test {
protected:
    const HohmannTransfer leo_geo = compute_hohmann(LEO_ALT, GEO_ALT);
};


// ---------------------------------------------------------------------------
// Physical constants
// ---------------------------------------------------------------------------
TEST(DynamicsConstants, MuValue) {
    EXPECT_DOUBLE_EQ(MU, 398600.4418);
}

TEST(DynamicsConstants, REarthValue) {
    EXPECT_DOUBLE_EQ(R_EARTH, 6378.137);
}

TEST(DynamicsConstants, G0Value) {
    EXPECT_DOUBLE_EQ(G0, 9.80665);
}


// ---------------------------------------------------------------------------
// compute_hohmann - valid inputs
// ---------------------------------------------------------------------------
TEST_F(DynamicsTest, RadiiValues) {
    EXPECT_NEAR(leo_geo.r1, R1_REF, TOL);
    EXPECT_NEAR(leo_geo.r2, R2_REF, TOL);
}

TEST_F(DynamicsTest, SemiMajorAxis) {
    EXPECT_NEAR(leo_geo.a_transfer, A_REF, TOL);
}

TEST_F(DynamicsTest, DvDepartureParity) {
    // Cross-language parity: matches reference formula to 1e-6 km/s
    const auto ref = ref_hohmann(LEO_ALT, GEO_ALT);
    EXPECT_NEAR(leo_geo.dv_departure, ref.dv1, TOL);
}

TEST_F(DynamicsTest, DvArrivalParity) {
    const auto ref = ref_hohmann(LEO_ALT, GEO_ALT);
    EXPECT_NEAR(leo_geo.dv_arrival, ref.dv2, TOL);
}

TEST_F(DynamicsTest, TotalDvParity) {
    const auto ref = ref_hohmann(LEO_ALT, GEO_ALT);
    EXPECT_NEAR(leo_geo.total_dv(), ref.total, TOL);
}

TEST_F(DynamicsTest, TofParity) {
    const auto ref = ref_hohmann(LEO_ALT, GEO_ALT);
    EXPECT_NEAR(leo_geo.tof, ref.tof, TOL);
}

TEST_F(DynamicsTest, KnownLeoGeoDvDeparture) {
    // LEO-to-GEO departure burn ~2.4 km/s (Vallado Table 6-1)
    EXPECT_GT(leo_geo.dv_departure, 2.3);
    EXPECT_LT(leo_geo.dv_departure, 2.5);
}

TEST_F(DynamicsTest, KnownLeoGeoDvArrival) {
    EXPECT_GT(leo_geo.dv_arrival, 1.3);
    EXPECT_LT(leo_geo.dv_arrival, 1.6);
}

TEST_F(DynamicsTest, KnownLeoGeoTotalDv) {
    // LEO-to-GEO total dv ~3.9 km/s
    EXPECT_GT(leo_geo.total_dv(), 3.7);
    EXPECT_LT(leo_geo.total_dv(), 4.1);
}

TEST_F(DynamicsTest, KnownLeoGeoTofHours) {
    EXPECT_GT(leo_geo.tof_hours(), 4.5);
    EXPECT_LT(leo_geo.tof_hours(), 6.0);
}

TEST_F(DynamicsTest, SameAltitudeZeroDv) {
    const auto t = compute_hohmann(LEO_ALT, LEO_ALT);
    EXPECT_NEAR(t.dv_departure, 0.0, TOL);
    EXPECT_NEAR(t.dv_arrival,   0.0, TOL);
    EXPECT_NEAR(t.total_dv(),   0.0, TOL);
}

TEST_F(DynamicsTest, ReverseTransferPositiveDv) {
    const auto t = compute_hohmann(GEO_ALT, LEO_ALT);
    EXPECT_GT(t.total_dv(), 0.0);
}

TEST_F(DynamicsTest, ReverseSymmetryTotalDv) {
    const auto fwd = compute_hohmann(LEO_ALT, GEO_ALT);
    const auto rev = compute_hohmann(GEO_ALT, LEO_ALT);
    EXPECT_NEAR(fwd.total_dv(), rev.total_dv(), TOL);
}

TEST_F(DynamicsTest, ReverseSymmetryTof) {
    const auto fwd = compute_hohmann(LEO_ALT, GEO_ALT);
    const auto rev = compute_hohmann(GEO_ALT, LEO_ALT);
    EXPECT_NEAR(fwd.tof, rev.tof, TOL);
}

TEST_F(DynamicsTest, TotalDvEqualsSum) {
    EXPECT_NEAR(leo_geo.total_dv(),
                leo_geo.dv_departure + leo_geo.dv_arrival, TOL);
}

TEST_F(DynamicsTest, TofHoursConversion) {
    EXPECT_NEAR(leo_geo.tof_hours(), leo_geo.tof / 3600.0, TOL);
}

TEST_F(DynamicsTest, SemiMajorAxisBetweenRadii) {
    EXPECT_GT(leo_geo.a_transfer, leo_geo.r1);
    EXPECT_LT(leo_geo.a_transfer, leo_geo.r2);
}

TEST_F(DynamicsTest, SmallAltitudeDifference) {
    const auto t = compute_hohmann(400.0, 401.0);
    EXPECT_GT(t.total_dv(), 0.0);
    EXPECT_LT(t.total_dv(), 0.1);
}

TEST_F(DynamicsTest, LargeAltitudeDifference) {
    EXPECT_NO_THROW(static_cast<void>(compute_hohmann(400.0, 100000.0)));
}


// ---------------------------------------------------------------------------
// compute_hohmann - invalid inputs
// ---------------------------------------------------------------------------
TEST(DynamicsValidation, NegativeH1Throws) {
    EXPECT_THROW(static_cast<void>(compute_hohmann(-100.0, GEO_ALT)), std::invalid_argument);
}

TEST(DynamicsValidation, NegativeH2Throws) {
    EXPECT_THROW(static_cast<void>(compute_hohmann(LEO_ALT, -100.0)), std::invalid_argument);
}

TEST(DynamicsValidation, ZeroH1Throws) {
    EXPECT_THROW(static_cast<void>(compute_hohmann(0.0, GEO_ALT)), std::invalid_argument);
}

TEST(DynamicsValidation, ZeroH2Throws) {
    EXPECT_THROW(static_cast<void>(compute_hohmann(LEO_ALT, 0.0)), std::invalid_argument);
}

TEST(DynamicsValidation, BothNegativeThrows) {
    EXPECT_THROW(static_cast<void>(compute_hohmann(-100.0, -200.0)), std::invalid_argument);
}

TEST(DynamicsValidation, NanInputThrows) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(static_cast<void>(compute_hohmann(nan, GEO_ALT)), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(compute_hohmann(LEO_ALT, nan)), std::invalid_argument);
}

TEST(DynamicsValidation, InfInputThrows) {
    const double inf = std::numeric_limits<double>::infinity();
    EXPECT_THROW(static_cast<void>(compute_hohmann(inf, GEO_ALT)), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(compute_hohmann(LEO_ALT, inf)), std::invalid_argument);
}


// ---------------------------------------------------------------------------
// circular_velocity
// ---------------------------------------------------------------------------
TEST(DynamicsCircularVelocity, LeoValue) {
    const double vc = circular_velocity(R1_REF);
    EXPECT_NEAR(vc, std::sqrt(MU / R1_REF), TOL);
}

TEST(DynamicsCircularVelocity, NegativeRadiusThrows) {
    EXPECT_THROW(static_cast<void>(circular_velocity(-1.0)), std::invalid_argument);
}

TEST(DynamicsCircularVelocity, ZeroRadiusThrows) {
    EXPECT_THROW(static_cast<void>(circular_velocity(0.0)), std::invalid_argument);
}

TEST(DynamicsCircularVelocity, NonFiniteRadiusThrows) {
    EXPECT_THROW(static_cast<void>(circular_velocity(std::numeric_limits<double>::quiet_NaN())),
                 std::invalid_argument);
    EXPECT_THROW(static_cast<void>(circular_velocity(std::numeric_limits<double>::infinity())),
                 std::invalid_argument);
}


// ---------------------------------------------------------------------------
// orbital_period
// ---------------------------------------------------------------------------
TEST(DynamicsOrbitalPeriod, GeoPeriodApprox24h) {
    const double T = orbital_period(R2_REF);
    EXPECT_NEAR(T / 3600.0, 24.0, 0.1);
}

TEST(DynamicsOrbitalPeriod, FormulaConsistency) {
    const double T = orbital_period(A_REF);
    const double expected = 2.0 * PI * A_REF * std::sqrt(A_REF / MU);
    EXPECT_NEAR(T, expected, TOL);
}

TEST(DynamicsOrbitalPeriod, NegativeSmaThrows) {
    EXPECT_THROW(static_cast<void>(orbital_period(-1.0)), std::invalid_argument);
}

TEST(DynamicsOrbitalPeriod, NonFiniteSmaThrows) {
    EXPECT_THROW(static_cast<void>(orbital_period(std::numeric_limits<double>::quiet_NaN())),
                 std::invalid_argument);
    EXPECT_THROW(static_cast<void>(orbital_period(std::numeric_limits<double>::infinity())),
                 std::invalid_argument);
}


// ---------------------------------------------------------------------------
// Parameterized transfer scenarios
// ---------------------------------------------------------------------------
struct TransferScenario { double h1, h2, dv_lo, dv_hi; };

class DynamicsParameterizedTest
    : public ::testing::TestWithParam<TransferScenario> {};

TEST_P(DynamicsParameterizedTest, DeltaVInExpectedRange) {
    const auto [h1, h2, dv_lo, dv_hi] = GetParam();
    const auto t = compute_hohmann(h1, h2);
    EXPECT_GE(t.total_dv(), dv_lo);
    EXPECT_LE(t.total_dv(), dv_hi);
    EXPECT_GT(t.tof, 0.0);
}

INSTANTIATE_TEST_SUITE_P(
    ScenarioSuite,
    DynamicsParameterizedTest,
    ::testing::Values(
        TransferScenario{200.0,   400.0,   0.0, 1.0},
        TransferScenario{400.0,   35786.0, 3.0, 5.0},
        TransferScenario{35786.0, 400.0,   3.0, 5.0},
        TransferScenario{1000.0,  2000.0,  0.0, 2.0}
    )
);


// ---------------------------------------------------------------------------
// Golden reference values (shared verbatim with Python and MATLAB suites)
// ---------------------------------------------------------------------------
// Hardcoded golden values that anchor the 1e-6 cross-language parity
// guarantee. The identical literals appear in the Python (test_dynamics.py)
// and MATLAB (TestDynamics.m) suites. Unlike the formula-derived checks,
// these catch a wrong-but-self-consistent formula or a unit regression in
// any single language. Values are the LEO (400 km) to GEO (35786 km)
// two-impulse transfer.
TEST(DynamicsGolden, DvDeparture) {
    const auto t = compute_hohmann(400.0, 35786.0);
    EXPECT_NEAR(t.dv_departure, 2.3974725168152418, 1e-6);
}

TEST(DynamicsGolden, DvArrival) {
    const auto t = compute_hohmann(400.0, 35786.0);
    EXPECT_NEAR(t.dv_arrival, 1.4564866995935786, 1e-6);
}

TEST(DynamicsGolden, TotalDv) {
    const auto t = compute_hohmann(400.0, 35786.0);
    EXPECT_NEAR(t.total_dv(), 3.8539592164088203, 1e-6);
}

TEST(DynamicsGolden, TofSeconds) {
    const auto t = compute_hohmann(400.0, 35786.0);
    EXPECT_NEAR(t.tof, 19048.562509797113, 1e-6);
}

TEST(DynamicsGolden, ATransfer) {
    const auto t = compute_hohmann(400.0, 35786.0);
    EXPECT_NEAR(t.a_transfer, 24471.137, 1e-6);
}


// ---------------------------------------------------------------------------
// Plane change and low-thrust spiral (golden literals shared with Python
// and MATLAB suites)
// ---------------------------------------------------------------------------
TEST(PlaneChangeAndSpiral, ZeroPlaneChangeMatchesCoplanar) {
    const auto a = compute_hohmann(400.0, 35786.0);
    const auto b = compute_hohmann(400.0, 35786.0, 0.0);
    EXPECT_EQ(a.dv_departure, b.dv_departure);
    EXPECT_EQ(a.dv_arrival, b.dv_arrival);
}

TEST(PlaneChangeAndSpiral, GoldenHohmannPlaneChange) {
    const auto r = compute_hohmann(400.0, 35786.0, 28.5);
    EXPECT_NEAR(r.dv_departure, 2.3974725168152418, 1e-6);
    EXPECT_NEAR(r.dv_arrival,   1.824062866543534,  1e-6);
    EXPECT_NEAR(r.total_dv(),   4.221535383358775,  1e-6);
}

TEST(PlaneChangeAndSpiral, PlaneChangeAtHigherOrbitOnDescent) {
    const auto r = compute_hohmann(35786.0, 400.0, 28.5);
    EXPECT_NEAR(r.dv_departure, -1.824062866543534,  1e-6);
    EXPECT_NEAR(r.dv_arrival,   -2.3974725168152418, 1e-6);
}

TEST(PlaneChangeAndSpiral, PurePlaneChangeSameAltitude) {
    const auto r = compute_hohmann(400.0, 400.0, 60.0);
    const double vc = circular_velocity(constants::R_EARTH + 400.0);
    EXPECT_NEAR(r.total_dv(), 2.0 * vc * std::sin(30.0 * constants::PI / 180.0), 1e-6);
}

TEST(PlaneChangeAndSpiral, HohmannInvalidPlaneChange) {
    EXPECT_THROW(static_cast<void>(compute_hohmann(400.0, 35786.0, -1.0)), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(compute_hohmann(400.0, 35786.0, 181.0)), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(compute_hohmann(400.0, 35786.0, std::nan(""))), std::invalid_argument);
}

TEST(PlaneChangeAndSpiral, GoldenSpiralCoplanar) {
    EXPECT_NEAR(spiral_delta_v(400.0, 35786.0), 4.593896886396704, 1e-6);
    EXPECT_NEAR(spiral_delta_v(400.0, 85000.0), 5.579994414916758, 1e-6);
}

TEST(PlaneChangeAndSpiral, GoldenSpiralPlaneChange) {
    EXPECT_NEAR(spiral_delta_v(400.0, 35786.0, 28.5), 5.897522252616661, 1e-6);
    EXPECT_NEAR(spiral_delta_v(35786.0, 400.0, 28.5), 5.897522252616661, 1e-6);
}

TEST(PlaneChangeAndSpiral, SpiralExceedsHohmann) {
    EXPECT_GT(spiral_delta_v(400.0, 35786.0), compute_hohmann(400.0, 35786.0).total_dv());
}

TEST(PlaneChangeAndSpiral, SpiralInvalidInputs) {
    EXPECT_THROW(static_cast<void>(spiral_delta_v(-400.0, 35786.0)), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(spiral_delta_v(400.0, 35786.0, 120.0)), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(spiral_delta_v(400.0, 35786.0, -1.0)), std::invalid_argument);
}
