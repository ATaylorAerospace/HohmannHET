// Author: A Taylor | Purpose: Keplerian dynamics and Hohmann transfer | Ref: Vallado/Curtis
#pragma once

/**
 * @file dynamics.hpp
 * @brief Keplerian orbital dynamics and two-impulse Hohmann transfer.
 *
 * Implements the Hohmann transfer following:
 *   - Vallado, "Fundamentals of Astrodynamics and Applications," 4th ed.
 *   - Curtis, "Orbital Mechanics for Engineering Students," 3rd ed.
 *
 * All lengths in km, velocities in km/s, time in seconds unless noted.
 *
 * @author A Taylor
 * @ref Vallado/Curtis
 */

#include <cmath>
#include <stdexcept>

namespace hohmann_het {

// ---------------------------------------------------------------------------
// Physical constants
// ---------------------------------------------------------------------------
namespace constants {

/// Earth gravitational parameter [km^3/s^2]
inline constexpr double MU = 398600.4418;

/// Earth equatorial radius [km]
inline constexpr double R_EARTH = 6378.137;

/// Standard gravity [m/s^2]
inline constexpr double G0 = 9.80665;

/// Mathematical constant pi
inline constexpr double PI = 3.14159265358979323846;

} // namespace constants


// ---------------------------------------------------------------------------
// Result struct
// ---------------------------------------------------------------------------
/**
 * @brief Results of a two-impulse Hohmann transfer computation.
 *
 * All lengths in km, velocities in km/s, time in seconds.
 */
struct HohmannTransfer {
    double r1;            ///< Initial orbit radius [km]
    double r2;            ///< Final   orbit radius [km]
    double a_transfer;    ///< Transfer ellipse semi-major axis [km]
    double dv_departure;  ///< First  impulsive delta-V [km/s]
    double dv_arrival;    ///< Second impulsive delta-V [km/s]
    double tof;           ///< Transfer time-of-flight [s]

    /// Total delta-V (absolute sum of both burns) [km/s]
    [[nodiscard]] double total_dv() const noexcept {
        return std::abs(dv_departure) + std::abs(dv_arrival);
    }

    /// Transfer time-of-flight in hours
    [[nodiscard]] constexpr double tof_hours() const noexcept {
        return tof / 3600.0;
    }
};


// ---------------------------------------------------------------------------
// Public functions
// ---------------------------------------------------------------------------
/**
 * @brief Compute a two-impulse Hohmann transfer between circular orbits.
 *
 * @par Mathematical formulation
 *
 * Orbital radii:
 * @f[ r_i = R_\oplus + h_i @f]
 *
 * Transfer semi-major axis:
 * @f[ a_t = \frac{r_1 + r_2}{2} @f]
 *
 * Circular orbit velocities:
 * @f[ v_{c,i} = \sqrt{\frac{\mu}{r_i}} @f]
 *
 * Transfer orbit velocities at periapsis / apoapsis:
 * @f[ v_{t,1} = \sqrt{\mu \left(\frac{2}{r_1} - \frac{1}{a_t}\right)}, \quad
 *     v_{t,2} = \sqrt{\mu \left(\frac{2}{r_2} - \frac{1}{a_t}\right)} @f]
 *
 * Impulsive burns:
 * @f[ \Delta v_1 = v_{t,1} - v_{c,1}, \quad
 *     \Delta v_2 = v_{c,2} - v_{t,2} @f]
 *
 * Transfer time-of-flight (half-period of transfer ellipse):
 * @f[ T = \pi \sqrt{\frac{a_t^3}{\mu}} @f]
 *
 * @par Optional plane change
 * A plane change @f$\Delta i@f$ is combined entirely with the burn at the
 * higher orbit (the apogee of the transfer ellipse), where the velocity is
 * lowest. With @f$v_t@f$ and @f$v_c@f$ the transfer and circular speeds at
 * that radius, the combined burn is
 * @f[ \left|\Delta v\right| = \sqrt{v_t^2 + v_c^2 - 2 v_t v_c \cos\Delta i} @f]
 * and it keeps the sign of the in-plane burn. The other burn is unchanged.
 *
 * @param h1  Initial orbit altitude above Earth [km]. Must be positive.
 * @param h2  Final   orbit altitude above Earth [km]. Must be positive.
 * @param plane_change_deg  Plane change [deg] in [0, 180]. Default 0.
 * @return    HohmannTransfer struct with all computed parameters.
 * @throws std::invalid_argument if either altitude is non-positive or the
 *         plane change is out of range.
 */
[[nodiscard]] inline HohmannTransfer compute_hohmann(
    double h1, double h2, double plane_change_deg = 0.0)
{
    using namespace constants;

    if (!std::isfinite(h1) || !std::isfinite(h2) || h1 <= 0.0 || h2 <= 0.0)
        throw std::invalid_argument("Orbit altitudes must be finite and positive.");
    if (!std::isfinite(plane_change_deg) || plane_change_deg < 0.0 || plane_change_deg > 180.0)
        throw std::invalid_argument("Plane change must be finite and within [0, 180] degrees.");

    const double r1 = R_EARTH + h1;
    const double r2 = R_EARTH + h2;
    const double a  = (r1 + r2) * 0.5;

    const double mu_over_a = MU / a;

    const double vc1 = std::sqrt(MU / r1);
    const double vc2 = std::sqrt(MU / r2);
    const double vt1 = std::sqrt(2.0 * MU / r1 - mu_over_a);
    const double vt2 = std::sqrt(2.0 * MU / r2 - mu_over_a);

    double dv1 = vt1 - vc1;
    double dv2 = vc2 - vt2;
    if (plane_change_deg > 0.0) {
        const double cos_di = std::cos(plane_change_deg * PI / 180.0);
        if (r2 >= r1) {
            const double mag = std::sqrt(vt2 * vt2 + vc2 * vc2 - 2.0 * vt2 * vc2 * cos_di);
            dv2 = std::copysign(mag, dv2);
        } else {
            const double mag = std::sqrt(vt1 * vt1 + vc1 * vc1 - 2.0 * vt1 * vc1 * cos_di);
            dv1 = std::copysign(mag, dv1);
        }
    }
    const double tof = PI * a * std::sqrt(a / MU);

    return HohmannTransfer{r1, r2, a, dv1, dv2, tof};
}


/**
 * @brief Delta-V of a continuous low-thrust spiral between circular orbits.
 *
 * Edelbaum's analytical solution for a many-revolution, constant
 * acceleration transfer between circular orbits with an optional plane
 * change @f$\Delta i@f$ (radians in the formula):
 * @f[ \Delta v = \sqrt{v_{c,1}^2 - 2 v_{c,1} v_{c,2}
 *                 \cos\!\left(\frac{\pi}{2} \Delta i\right) + v_{c,2}^2} @f]
 *
 * For a coplanar transfer this reduces to
 * @f$\Delta v = \left|v_{c,1} - v_{c,2}\right|@f$. The solution holds for
 * @f$\Delta i \le 2@f$ rad (about 114.59 degrees).
 *
 * @param h1  Initial orbit altitude [km]. Must be positive.
 * @param h2  Final   orbit altitude [km]. Must be positive.
 * @param plane_change_deg  Plane change [deg] in [0, 360/pi]. Default 0.
 * @return    Low-thrust spiral delta-V [km/s].
 * @throws std::invalid_argument on invalid inputs.
 */
[[nodiscard]] inline double spiral_delta_v(
    double h1, double h2, double plane_change_deg = 0.0)
{
    using namespace constants;

    if (!std::isfinite(h1) || !std::isfinite(h2) || h1 <= 0.0 || h2 <= 0.0)
        throw std::invalid_argument("Orbit altitudes must be finite and positive.");
    if (!std::isfinite(plane_change_deg) || plane_change_deg < 0.0 ||
        plane_change_deg > 360.0 / PI)
        throw std::invalid_argument("Plane change must be finite and within [0, 360/pi] degrees.");

    const double v1 = std::sqrt(MU / (R_EARTH + h1));
    const double v2 = std::sqrt(MU / (R_EARTH + h2));
    if (plane_change_deg > 0.0) {
        const double cos_term = std::cos(0.5 * PI * (plane_change_deg * PI / 180.0));
        return std::sqrt(v1 * v1 - 2.0 * v1 * v2 * cos_term + v2 * v2);
    }
    return std::abs(v1 - v2);
}


/**
 * @brief Circular orbit speed at radius @p r.
 *
 * @f[ v_c = \sqrt{\frac{\mu}{r}} @f]
 *
 * @param r  Orbital radius [km]. Must be positive.
 * @return   Circular velocity [km/s].
 * @throws std::invalid_argument if radius is non-positive or non-finite.
 */
[[nodiscard]] inline double circular_velocity(double r)
{
    if (!std::isfinite(r) || r <= 0.0)
        throw std::invalid_argument("Orbital radius must be finite and positive.");
    return std::sqrt(constants::MU / r);
}


/**
 * @brief Keplerian orbital period for semi-major axis @p a.
 *
 * @f[ T = 2\pi \sqrt{\frac{a^3}{\mu}} @f]
 *
 * @param a  Semi-major axis [km]. Must be positive.
 * @return   Orbital period [s].
 * @throws std::invalid_argument if semi-major axis is non-positive or non-finite.
 */
[[nodiscard]] inline double orbital_period(double a)
{
    if (!std::isfinite(a) || a <= 0.0)
        throw std::invalid_argument("Semi-major axis must be finite and positive.");
    return 2.0 * constants::PI * a * std::sqrt(a / constants::MU);
}

} // namespace hohmann_het
