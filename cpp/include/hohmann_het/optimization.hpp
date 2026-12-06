// Author: A Taylor | Purpose: Mission optimization for HET transfers | Ref: Vallado/Curtis
#pragma once

/**
 * @file optimization.hpp
 * @brief Mission optimization solvers for HET orbital transfers.
 *
 * Implements golden-section search for minimizing a composite
 * propellant-mass / burn-time objective over specific impulse.
 *
 * The golden-section algorithm is numerically identical to the Python
 * and MATLAB implementations, guaranteeing cross-language result parity
 * within floating-point tolerance (1e-6).
 *
 * @author A Taylor
 * @ref Vallado/Curtis
 */

#include <cmath>
#include <stdexcept>

#include "dynamics.hpp"
#include "propulsion.hpp"

namespace hohmann_het {

// ---------------------------------------------------------------------------
// Result struct
// ---------------------------------------------------------------------------
/**
 * @brief Result of a specific-impulse optimization.
 */
struct OptimizationResult {
    double optimal_isp;      ///< Optimal specific impulse [s]
    double propellant_mass;  ///< Propellant mass at the optimum [kg]
    double burn_time;        ///< Burn time at the optimum [s]
    double objective_value;  ///< Composite objective value at the optimum
};


// ---------------------------------------------------------------------------
// Core algorithm
// ---------------------------------------------------------------------------
/**
 * @brief Golden-section search for the minimum of a unimodal scalar function.
 *
 * Converges to within @p tol of the true minimum location.
 *
 * The interval is reduced at each step by the golden ratio:
 * @f[ \varphi = \frac{1 + \sqrt{5}}{2} \approx 1.618 @f]
 *
 * The two interior probe points are cached between iterations so that only
 * a single new @p func evaluation is required per step (one interior point
 * and its value are always reused), roughly halving the number of objective
 * evaluations compared with a naive two-evaluation loop. The same caching
 * scheme is used in the Python and MATLAB ports to preserve cross-language
 * parity.
 *
 * @p func is taken as a template parameter rather than a std::function so
 * the supplied callable is inlined and no type-erasure or heap allocation
 * occurs on the optimization hot path.
 *
 * @tparam F     Callable type with signature double(double).
 * @param func   Scalar function to minimize.
 * @param a      Left  bound of search interval.
 * @param b      Right bound of search interval.
 * @param tol    Convergence tolerance on interval width.
 * @return       Approximate location of the minimum.
 */
template <typename F>
double golden_section_minimize(F func, double a, double b, double tol = 1e-9)
{
    if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(tol))
        throw std::invalid_argument("Search bounds and tolerance must be finite.");
    if (b <= a)
        throw std::invalid_argument("Search bounds must satisfy a < b.");
    if (tol <= 0.0)
        throw std::invalid_argument("Convergence tolerance must be strictly positive.");

    const double gr = (std::sqrt(5.0) + 1.0) / 2.0;
    double c = b - (b - a) / gr;
    double d = a + (b - a) / gr;
    double fc = func(c);
    double fd = func(d);

    while (std::abs(b - a) > tol) {
        if (fc < fd) {
            b = d;
            d = c;
            fd = fc;
            c = b - (b - a) / gr;
            fc = func(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + (b - a) / gr;
            fd = func(d);
        }
    }
    return (a + b) / 2.0;
}


// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------
/**
 * @brief Optimize specific impulse to minimize a composite propellant-time objective.
 *
 * @par Objective function
 * @f[
 *   J(I_{sp}) = \frac{m_p(I_{sp})}{m_0}
 *             + \lambda \frac{T_b(I_{sp})}{T_{\rm ref}}
 * @f]
 *
 * Propellant mass (Tsiolkovsky):
 * @f[ m_p = m_0 \left(1 - e^{-\Delta v / (g_0 I_{sp})}\right) @f]
 *
 * Power-limited burn time (constant thrust, propellant mass divided by the
 * mass flow @f$\dot{m} = 2 \eta_a P_d / v_e^2@f$; identical to burn_time()):
 * @f[ T_b = \frac{m_p \, v_e^2}{2 \eta_a P_d}
 *         = \frac{m_0 \left(1 - e^{-\Delta v / v_e}\right) v_e^2}{2 \eta_a P_d},
 *     \quad v_e = g_0 I_{sp} @f]
 *
 * @f$T_{\rm ref}@f$ is @f$T_b@f$ evaluated at @f$I_{sp,\min}@f$.
 *
 * Minimized via golden-section search over
 * @f$I_{sp} \in [I_{sp,\min},\ I_{sp,\max}]@f$.
 *
 * @param m_initial         Spacecraft wet mass [kg]. Must be positive.
 * @param delta_v           Required delta-V [m/s]. Must be positive.
 * @param discharge_power   Available thruster power [W]. Must be positive.
 * @param anode_efficiency  HET anode efficiency @f$\eta_a \in (0,1)@f$.
 * @param isp_min           Lower bound of Isp search [s]. Default 500.
 * @param isp_max           Upper bound of Isp search [s]. Default 5000.
 * @param lambda_weight     Burn-time penalty weight @f$\lambda \ge 0@f$. Default 1e-4.
 * @return                  OptimizationResult with optimal Isp and mission parameters.
 * @throws std::invalid_argument on invalid inputs.
 */
[[nodiscard]] inline OptimizationResult optimize_isp(
    double m_initial,
    double delta_v,
    double discharge_power,
    double anode_efficiency,
    double isp_min        = 500.0,
    double isp_max        = 5000.0,
    double lambda_weight  = 1e-4)
{
    if (!std::isfinite(m_initial) || !std::isfinite(delta_v) || !std::isfinite(discharge_power) ||
        m_initial <= 0.0 || delta_v <= 0.0 || discharge_power <= 0.0)
        throw std::invalid_argument("Mass, delta-V, and power must be finite and strictly positive.");
    if (!std::isfinite(anode_efficiency) || anode_efficiency <= 0.0 || anode_efficiency >= 1.0)
        throw std::invalid_argument("Anode efficiency must be in (0, 1).");
    if (!std::isfinite(isp_min) || !std::isfinite(isp_max) || isp_min <= 0.0 || isp_max <= isp_min)
        throw std::invalid_argument("Isp bounds must be finite and satisfy 0 < isp_min < isp_max.");
    if (!std::isfinite(lambda_weight) || lambda_weight < 0.0)
        throw std::invalid_argument("lambda_weight must be finite and non-negative.");

    const double g0    = constants::G0;
    const double ve_ref = isp_min * g0;
    const double T_ref  = m_initial * (1.0 - std::exp(-delta_v / ve_ref)) * ve_ref * ve_ref
                          / (2.0 * anode_efficiency * discharge_power);

    auto objective = [&](double isp_s) -> double {
        const double ve      = isp_s * g0;
        const double mp_frac = 1.0 - std::exp(-delta_v / ve);
        const double t_burn  = m_initial * mp_frac * ve * ve
                               / (2.0 * anode_efficiency * discharge_power);
        return mp_frac + lambda_weight * (t_burn / T_ref);
    };

    const double isp_opt = golden_section_minimize(objective, isp_min, isp_max);
    const double ve_opt  = isp_opt * g0;
    const double mp_opt  = m_initial * (1.0 - std::exp(-delta_v / ve_opt));
    const double tb_opt  = mp_opt * ve_opt * ve_opt
                           / (2.0 * anode_efficiency * discharge_power);
    const double J_opt   = objective(isp_opt);

    return OptimizationResult{isp_opt, mp_opt, tb_opt, J_opt};
}


/**
 * @brief Compute Hohmann delta-V then optimize Isp for minimum propellant.
 *
 * Convenience wrapper combining compute_hohmann() and optimize_isp().
 * Matches the Python and MATLAB min_propellant_transfer() API for
 * tri-language parity.
 *
 * @param h1                Initial orbit altitude [km].
 * @param h2                Final orbit altitude [km].
 * @param m_initial         Spacecraft wet mass [kg].
 * @param discharge_power   Available HET power [W].
 * @param anode_efficiency  Anode efficiency in (0, 1).
 * @param isp_min           Lower Isp search bound [s]. Default 500.
 * @param isp_max           Upper Isp search bound [s]. Default 5000.
 * @param lambda_weight     Burn-time penalty weight @f$\lambda \ge 0@f$. Default 1e-4.
 * @return OptimizationResult
 */
[[nodiscard]] inline OptimizationResult min_propellant_transfer(
    double h1,
    double h2,
    double m_initial,
    double discharge_power,
    double anode_efficiency,
    double isp_min       = 500.0,
    double isp_max       = 5000.0,
    double lambda_weight = 1e-4)
{
    const auto transfer = compute_hohmann(h1, h2);
    // Convert total_dv from km/s to m/s for optimize_isp
    const double dv_ms = transfer.total_dv() * 1000.0;
    return optimize_isp(
        m_initial, dv_ms, discharge_power, anode_efficiency,
        isp_min, isp_max, lambda_weight);
}

} // namespace hohmann_het
