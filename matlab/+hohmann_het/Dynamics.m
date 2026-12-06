% Author: A Taylor | Purpose: Keplerian dynamics and Hohmann transfer | Ref: Vallado/Curtis
classdef Dynamics
% DYNAMICS - Keplerian orbital dynamics and two-impulse Hohmann transfer.
%
% Implements the Hohmann transfer following:
%   Vallado, "Fundamentals of Astrodynamics and Applications," 4th ed.
%   Curtis, "Orbital Mechanics for Engineering Students," 3rd ed.
%
% All lengths in km, velocities in km/s, time in seconds unless noted.
%
% Usage:
%   result = hohmann_het.Dynamics.compute_hohmann(400, 35786)
%   vc     = hohmann_het.Dynamics.circular_velocity(6778.137)
%   T      = hohmann_het.Dynamics.orbital_period(24471.137)
%
% Author: A Taylor | Ref: Vallado/Curtis

    properties (Constant, Access = private)
        %% Physical constants
        MU      = 398600.4418;  % Earth gravitational parameter [km^3/s^2]
        R_EARTH = 6378.137;     % Earth equatorial radius [km]
    end

    methods (Static)

        function result = compute_hohmann(h1, h2, plane_change_deg)
        % COMPUTE_HOHMANN  Two-impulse Hohmann transfer between circular orbits.
        %
        % Implements Vallado Section 6.3 (impulsive Hohmann transfer).
        %
        % Equations (LaTeX):
        %
        %   r_i = R_E + h_i
        %
        %   a_t = (r_1 + r_2) / 2
        %
        %   v_{c,i} = sqrt(mu / r_i)
        %
        %   v_{t,1} = sqrt(mu * (2/r_1 - 1/a_t)),
        %   v_{t,2} = sqrt(mu * (2/r_2 - 1/a_t))
        %
        %   Delta_v_1 = v_{t,1} - v_{c,1},
        %   Delta_v_2 = v_{c,2} - v_{t,2}
        %
        %   T = pi * sqrt(a_t^3 / mu)
        %
        % Optional plane change:
        %   A plane change Delta_i is combined entirely with the burn at
        %   the higher orbit (the apogee of the transfer ellipse), where
        %   the velocity is lowest. With v_t and v_c the transfer and
        %   circular speeds at that radius, the combined burn is
        %
        %   |Delta_v| = sqrt(v_t^2 + v_c^2 - 2 * v_t * v_c * cos(Delta_i))
        %
        %   and it keeps the sign of the in-plane burn. The other burn is
        %   unchanged.
        %
        % Inputs:
        %   h1 - Initial orbit altitude [km], positive finite scalar
        %   h2 - Final   orbit altitude [km], positive finite scalar
        %   plane_change_deg - plane change [deg] in [0, 180] (default 0)
        %
        % Output:
        %   result - struct with fields:
        %       r1           - initial orbit radius [km]
        %       r2           - final   orbit radius [km]
        %       a_transfer   - transfer semi-major axis [km]
        %       dv_departure - departure burn delta-V [km/s]
        %       dv_arrival   - arrival  burn delta-V [km/s]
        %       tof          - time of flight [s]
        %       total_dv     - total delta-V [km/s]
        %       tof_hours    - time of flight [h]

            arguments
                h1 (1,1) double {mustBePositive, mustBeFinite}
                h2 (1,1) double {mustBePositive, mustBeFinite}
                plane_change_deg (1,1) double {mustBeInRange(plane_change_deg, 0, 180)} = 0.0
            end

            MU_     = hohmann_het.Dynamics.MU;
            R_EARTH = hohmann_het.Dynamics.R_EARTH;

            r1 = R_EARTH + h1;
            r2 = R_EARTH + h2;
            a  = (r1 + r2) * 0.5;

            mu_over_a = MU_ / a;

            vc1 = sqrt(MU_ / r1);
            vc2 = sqrt(MU_ / r2);
            vt1 = sqrt(2.0 * MU_ / r1 - mu_over_a);
            vt2 = sqrt(2.0 * MU_ / r2 - mu_over_a);

            dv1 = vt1 - vc1;
            dv2 = vc2 - vt2;
            if plane_change_deg > 0.0
                cos_di = cos(plane_change_deg * pi / 180.0);
                if r2 >= r1
                    mag = sqrt(vt2 * vt2 + vc2 * vc2 - 2.0 * vt2 * vc2 * cos_di);
                    if dv2 < 0.0
                        dv2 = -mag;
                    else
                        dv2 = mag;
                    end
                else
                    mag = sqrt(vt1 * vt1 + vc1 * vc1 - 2.0 * vt1 * vc1 * cos_di);
                    if dv1 < 0.0
                        dv1 = -mag;
                    else
                        dv1 = mag;
                    end
                end
            end
            tof = pi * a * sqrt(a / MU_);

            result.r1           = r1;
            result.r2           = r2;
            result.a_transfer   = a;
            result.dv_departure = dv1;
            result.dv_arrival   = dv2;
            result.tof          = tof;
            result.total_dv     = abs(dv1) + abs(dv2);
            result.tof_hours    = tof / 3600.0;
        end

        function dv = spiral_delta_v(h1, h2, plane_change_deg)
        % SPIRAL_DELTA_V  Delta-V of a continuous low-thrust spiral [km/s].
        %
        % Edelbaum's analytical solution for a many-revolution, constant
        % acceleration transfer between circular orbits with an optional
        % plane change Delta_i (radians in the formula):
        %
        %   Delta_v = sqrt(v_{c,1}^2 - 2 * v_{c,1} * v_{c,2}
        %                  * cos(pi/2 * Delta_i) + v_{c,2}^2)
        %
        % For a coplanar transfer this reduces to |v_{c,1} - v_{c,2}|.
        % The solution holds for Delta_i <= 2 rad (about 114.59 degrees).
        %
        % Inputs:
        %   h1 - Initial orbit altitude [km], positive finite scalar
        %   h2 - Final   orbit altitude [km], positive finite scalar
        %   plane_change_deg - plane change [deg] in [0, 360/pi] (default 0)
        %
        % Output:
        %   dv - low-thrust spiral delta-V [km/s]

            arguments
                h1 (1,1) double {mustBePositive, mustBeFinite}
                h2 (1,1) double {mustBePositive, mustBeFinite}
                plane_change_deg (1,1) double {mustBeInRange(plane_change_deg, 0, 114.59155902616465)} = 0.0
            end

            MU_     = hohmann_het.Dynamics.MU;
            R_EARTH = hohmann_het.Dynamics.R_EARTH;

            v1 = sqrt(MU_ / (R_EARTH + h1));
            v2 = sqrt(MU_ / (R_EARTH + h2));
            if plane_change_deg > 0.0
                cos_term = cos(0.5 * pi * (plane_change_deg * pi / 180.0));
                dv = sqrt(v1 * v1 - 2.0 * v1 * v2 * cos_term + v2 * v2);
            else
                dv = abs(v1 - v2);
            end
        end

        function vc = circular_velocity(r)
        % CIRCULAR_VELOCITY  Circular orbit speed at radius r [km].
        %
        %   v_c = sqrt(mu / r)
        %
        % Input:
        %   r  - orbital radius [km], positive finite scalar
        %
        % Output:
        %   vc - circular velocity [km/s]

            arguments
                r (1,1) double {mustBePositive, mustBeFinite}
            end

            vc = sqrt(hohmann_het.Dynamics.MU / r);
        end

        function T = orbital_period(a)
        % ORBITAL_PERIOD  Keplerian orbital period [s].
        %
        %   T = 2*pi * sqrt(a^3 / mu)
        %
        % Input:
        %   a - semi-major axis [km], positive finite scalar
        %
        % Output:
        %   T - orbital period [s]

            arguments
                a (1,1) double {mustBePositive, mustBeFinite}
            end

            T = 2.0 * pi * a * sqrt(a / hohmann_het.Dynamics.MU);
        end

    end % methods (Static)
end % classdef
