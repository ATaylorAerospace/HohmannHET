# Author: A Taylor | Purpose: Keplerian dynamics and Hohmann transfer | Ref: Vallado/Curtis
"""Keplerian orbital dynamics module.

Implements two-impulse Hohmann transfer orbit computations following:
  - Vallado, "Fundamentals of Astrodynamics and Applications," 4th ed.
  - Curtis, "Orbital Mechanics for Engineering Students," 3rd ed.

All physical quantities are represented as astropy.units.Quantity objects.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import astropy.units as u

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------
#: Earth gravitational parameter [km^3 s^-2]
MU: u.Quantity = 398600.4418 * u.km**3 / u.s**2

#: Earth equatorial radius [km]
R_EARTH: u.Quantity = 6378.137 * u.km


# ---------------------------------------------------------------------------
# Result dataclass
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class HohmannTransfer:
    """Results of a two-impulse Hohmann transfer computation.

    All attributes are :class:`astropy.units.Quantity` objects carrying
    explicit SI/km units.

    Attributes
    ----------
    r1 : u.Quantity
        Initial circular orbit radius [km].
    r2 : u.Quantity
        Final circular orbit radius [km].
    a_transfer : u.Quantity
        Transfer ellipse semi-major axis [km].
    dv_departure : u.Quantity
        First impulsive delta-V (perigee burn) [km/s].
    dv_arrival : u.Quantity
        Second impulsive delta-V (apogee burn) [km/s].
    tof : u.Quantity
        Transfer time-of-flight [s].
    """

    r1: u.Quantity
    r2: u.Quantity
    a_transfer: u.Quantity
    dv_departure: u.Quantity
    dv_arrival: u.Quantity
    tof: u.Quantity

    @property
    def total_dv(self) -> u.Quantity:
        r"""Total delta-V for the transfer.

        .. math::
            \Delta v_{\rm total} = \left|\Delta v_1\right| + \left|\Delta v_2\right|

        Returns
        -------
        u.Quantity
            Total delta-V [km/s].
        """
        return abs(self.dv_departure) + abs(self.dv_arrival)

    @property
    def tof_hours(self) -> u.Quantity:
        """Transfer time in hours."""
        return self.tof.to(u.hour)


# ---------------------------------------------------------------------------
# Public functions
# ---------------------------------------------------------------------------
def _plane_change_deg(plane_change: u.Quantity | float, max_deg: float) -> float:
    """Validate a plane-change angle and return it in degrees."""
    if isinstance(plane_change, u.Quantity):
        di = float(plane_change.to(u.deg).value)
    else:
        di = float(plane_change)
    if not math.isfinite(di) or di < 0.0 or di > max_deg:
        raise ValueError(f"Plane change must be finite and within [0, {max_deg:g}] degrees.")
    return di


def compute_hohmann(
    h1: u.Quantity | float,
    h2: u.Quantity | float,
    plane_change: u.Quantity | float = 0.0,
) -> HohmannTransfer:
    r"""Compute a two-impulse Hohmann transfer between circular orbits.

    Follows Vallado Section 6.3 (impulsive Hohmann transfer).

    **Orbital radii:**

    .. math::
        r_i = R_\oplus + h_i

    **Transfer semi-major axis:**

    .. math::
        a_t = \frac{r_1 + r_2}{2}

    **Circular orbit velocities:**

    .. math::
        v_{c,i} = \sqrt{\frac{\mu}{r_i}}

    **Transfer orbit velocities at periapsis / apoapsis:**

    .. math::
        v_{t,1} = \sqrt{\mu \left(\frac{2}{r_1} - \frac{1}{a_t}\right)}, \quad
        v_{t,2} = \sqrt{\mu \left(\frac{2}{r_2} - \frac{1}{a_t}\right)}

    **Impulsive burns:**

    .. math::
        \Delta v_1 = v_{t,1} - v_{c,1}, \quad
        \Delta v_2 = v_{c,2} - v_{t,2}

    **Transfer time-of-flight (half-period of transfer ellipse):**

    .. math::
        T = \pi \sqrt{\frac{a_t^3}{\mu}}

    **Optional plane change.** A plane change :math:`\Delta i` is combined
    entirely with the burn at the higher orbit (the apogee of the transfer
    ellipse), where the velocity is lowest. With :math:`v_t` and :math:`v_c`
    the transfer and circular speeds at that radius, the combined burn is

    .. math::
        \left|\Delta v\right| = \sqrt{v_t^2 + v_c^2 - 2 v_t v_c \cos\Delta i}

    and it keeps the sign of the in-plane burn. The other burn is unchanged.

    Parameters
    ----------
    h1 : astropy.units.Quantity or float
        Initial orbit altitude above Earth's surface.
        If plain ``float``, interpreted as km.
    h2 : astropy.units.Quantity or float
        Final orbit altitude above Earth's surface.
        If plain ``float``, interpreted as km.
    plane_change : astropy.units.Quantity or float
        Plane change :math:`\Delta i` in [0, 180] degrees. If plain
        ``float``, interpreted as degrees. Default 0 (coplanar).

    Returns
    -------
    HohmannTransfer
        Dataclass with all transfer parameters.

    Raises
    ------
    ValueError
        If either altitude is non-positive or non-finite, or the plane
        change is outside [0, 180] degrees.

    Examples
    --------
    >>> import astropy.units as u
    >>> from hohmann_het.dynamics import compute_hohmann
    >>> r = compute_hohmann(400.0 * u.km, 35786.0 * u.km)
    >>> print(f"total dv = {r.total_dv:.4f}")
    total dv = 3.8540 km / s
    """
    if not isinstance(h1, u.Quantity):
        h1 = float(h1) * u.km
    if not isinstance(h2, u.Quantity):
        h2 = float(h2) * u.km

    h1 = h1.to(u.km)
    h2 = h2.to(u.km)

    h1_val = float(h1.value)
    h2_val = float(h2.value)
    if not (math.isfinite(h1_val) and math.isfinite(h2_val)) or h1_val <= 0.0 or h2_val <= 0.0:
        raise ValueError("Orbit altitudes must be finite and positive.")
    di_deg = _plane_change_deg(plane_change, 180.0)

    r1 = R_EARTH + h1
    r2 = R_EARTH + h2
    a_t = (r1 + r2) * 0.5

    # Work in raw floats for speed; attach units to results
    mu = float(MU.value)        # km^3/s^2
    r1v = float(r1.value)       # km
    r2v = float(r2.value)       # km
    av  = float(a_t.value)      # km

    mu_over_a = mu / av

    vc1 = math.sqrt(mu / r1v)
    vc2 = math.sqrt(mu / r2v)
    vt1 = math.sqrt(2.0 * mu / r1v - mu_over_a)
    vt2 = math.sqrt(2.0 * mu / r2v - mu_over_a)

    dv1_val = vt1 - vc1
    dv2_val = vc2 - vt2
    if di_deg > 0.0:
        cos_di = math.cos(math.radians(di_deg))
        if r2v >= r1v:
            mag = math.sqrt(vt2 * vt2 + vc2 * vc2 - 2.0 * vt2 * vc2 * cos_di)
            dv2_val = math.copysign(mag, dv2_val)
        else:
            mag = math.sqrt(vt1 * vt1 + vc1 * vc1 - 2.0 * vt1 * vc1 * cos_di)
            dv1_val = math.copysign(mag, dv1_val)

    dv1 = dv1_val * (u.km / u.s)
    dv2 = dv2_val * (u.km / u.s)
    tof = math.pi * av * math.sqrt(av / mu) * u.s

    return HohmannTransfer(
        r1=r1,
        r2=r2,
        a_transfer=a_t,
        dv_departure=dv1,
        dv_arrival=dv2,
        tof=tof,
    )


def spiral_delta_v(
    h1: u.Quantity | float,
    h2: u.Quantity | float,
    plane_change: u.Quantity | float = 0.0,
) -> u.Quantity:
    r"""Delta-V of a continuous low-thrust spiral between circular orbits.

    Edelbaum's analytical solution for a many-revolution, constant
    acceleration transfer between circular orbits with an optional plane
    change :math:`\Delta i`:

    .. math::
        \Delta v = \sqrt{v_{c,1}^2 - 2 v_{c,1} v_{c,2}
                   \cos\!\left(\frac{\pi}{2} \Delta i\right) + v_{c,2}^2}

    with :math:`v_{c,i} = \sqrt{\mu / r_i}` and :math:`\Delta i` in radians.
    For a coplanar transfer this reduces to
    :math:`\Delta v = \left|v_{c,1} - v_{c,2}\right|`. The solution holds
    for :math:`\Delta i \le 2` rad (about 114.59 degrees).

    Parameters
    ----------
    h1 : astropy.units.Quantity or float
        Initial orbit altitude. If plain ``float``, interpreted as km.
    h2 : astropy.units.Quantity or float
        Final orbit altitude. If plain ``float``, interpreted as km.
    plane_change : astropy.units.Quantity or float
        Plane change in [0, 360/pi] degrees. If plain ``float``,
        interpreted as degrees. Default 0 (coplanar).

    Returns
    -------
    u.Quantity
        Low-thrust spiral delta-V [km/s].

    Raises
    ------
    ValueError
        If either altitude is non-positive or non-finite, or the plane
        change is outside the valid range.
    """
    if not isinstance(h1, u.Quantity):
        h1 = float(h1) * u.km
    if not isinstance(h2, u.Quantity):
        h2 = float(h2) * u.km

    h1_val = float(h1.to(u.km).value)
    h2_val = float(h2.to(u.km).value)
    if not (math.isfinite(h1_val) and math.isfinite(h2_val)) or h1_val <= 0.0 or h2_val <= 0.0:
        raise ValueError("Orbit altitudes must be finite and positive.")
    di_deg = _plane_change_deg(plane_change, 360.0 / math.pi)

    mu = float(MU.value)
    re = float(R_EARTH.value)
    v1 = math.sqrt(mu / (re + h1_val))
    v2 = math.sqrt(mu / (re + h2_val))
    if di_deg > 0.0:
        cos_term = math.cos(0.5 * math.pi * math.radians(di_deg))
        dv = math.sqrt(v1 * v1 - 2.0 * v1 * v2 * cos_term + v2 * v2)
    else:
        dv = abs(v1 - v2)
    return dv * (u.km / u.s)


def circular_velocity(r: u.Quantity | float) -> u.Quantity:
    r"""Circular orbit speed at radius *r*.

    .. math::
        v_c = \sqrt{\frac{\mu}{r}}

    Parameters
    ----------
    r : astropy.units.Quantity or float
        Orbital radius. If plain ``float``, interpreted as km.

    Returns
    -------
    u.Quantity
        Circular velocity [km/s].
    """
    if not isinstance(r, u.Quantity):
        r = float(r) * u.km
    r = r.to(u.km)
    rv = float(r.value)
    if not math.isfinite(rv) or rv <= 0.0:
        raise ValueError("Orbital radius must be finite and positive.")
    return math.sqrt(float(MU.value) / rv) * (u.km / u.s)


def orbital_period(a: u.Quantity | float) -> u.Quantity:
    r"""Keplerian orbital period.

    .. math::
        T = 2\pi \sqrt{\frac{a^3}{\mu}}

    Parameters
    ----------
    a : astropy.units.Quantity or float
        Semi-major axis. If plain ``float``, interpreted as km.

    Returns
    -------
    u.Quantity
        Orbital period [s].
    """
    if not isinstance(a, u.Quantity):
        a = float(a) * u.km
    a = a.to(u.km)
    av = float(a.value)
    if not math.isfinite(av) or av <= 0.0:
        raise ValueError("Semi-major axis must be finite and positive.")
    return 2.0 * math.pi * av * math.sqrt(av / float(MU.value)) * u.s
