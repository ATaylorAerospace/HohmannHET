% Author: A Taylor | Purpose: Hall Effect Thruster propulsion models | Ref: Vallado/Curtis
classdef Propulsion
% PROPULSION - High-fidelity Hall Effect Thruster (HET) models.
%
% Models anode efficiency, beam voltage, exhaust velocity, specific impulse,
% mass flow rate, and propellant budget.
%
% Reference:
%   Goebel & Katz, "Fundamentals of Electric Propulsion," JPL/Wiley, 2008.
%   Vallado, "Fundamentals of Astrodynamics and Applications," 4th ed.
%
% Usage:
%   state = hohmann_het.Propulsion.compute_het_state(300, 1350, 0.50)
%   mp    = hohmann_het.Propulsion.propellant_mass(1000, 3852.6, 1514)
%
% Author: A Taylor | Ref: Vallado/Curtis

    properties (Constant, Access = private)
        %% Physical constants
        G0       = 9.80665;          % Standard gravity [m/s^2]
        E_CHARGE = 1.602176634e-19;  % Elementary charge [C]
        M_XE     = 2.1801716e-25;    % Xenon atom mass [kg]  (131.293 u, CODATA 2022)
    end

    methods (Static)

        function state = compute_het_state(discharge_voltage, discharge_power, anode_efficiency)
        % COMPUTE_HET_STATE  Compute HET operating point from discharge parameters.
        %
        % Equations (LaTeX):
        %
        %   v_e = sqrt(2 * eta_a * e * V_d / m_Xe)   [beam exhaust velocity, m/s]
        %
        %   I_sp = v_e / g_0                           [specific impulse, s]
        %
        %   F = 2 * eta_a * P_d / v_e                 [thrust, N]
        %
        %   m_dot = F / v_e                            [mass flow rate, kg/s]
        %
        % Model assumption:
        %   The exhaust-velocity relation follows from the anode-efficiency
        %   definition eta_a = F^2 / (2 * m_dot * P_d) with P_d = I_d * V_d
        %   when the propellant flow equals the discharge current in mass
        %   units, m_dot = I_d * m_Xe / e. The returned mass flow therefore
        %   always equals P_d * m_Xe / (e * V_d). Real thrusters depart
        %   from this idealization, so treat the result as a first-order
        %   operating point rather than a thruster-specific prediction.
        %
        % Inputs:
        %   discharge_voltage  - anode discharge voltage [V],  positive scalar
        %   discharge_power    - input discharge power   [W],  positive scalar
        %   anode_efficiency   - anode efficiency eta_a in (0,1), scalar
        %
        % Output:
        %   state - struct with fields:
        %       isp              [s]
        %       exhaust_velocity [m/s]
        %       thrust           [N]
        %       mass_flow        [kg/s]
        %       anode_efficiency [-]
        %       discharge_power  [W]

            arguments
                discharge_voltage  (1,1) double {mustBePositive, mustBeFinite}
                discharge_power    (1,1) double {mustBePositive, mustBeFinite}
                anode_efficiency   (1,1) double {mustBeInRange(anode_efficiency, 0, 1, "exclusive")}
            end

            G0       = hohmann_het.Propulsion.G0;
            E_CHARGE = hohmann_het.Propulsion.E_CHARGE;
            M_XE     = hohmann_het.Propulsion.M_XE;

            ve   = sqrt(2.0 * anode_efficiency * E_CHARGE * discharge_voltage / M_XE);
            isp  = ve / G0;
            F    = 2.0 * anode_efficiency * discharge_power / ve;
            mdot = F / ve;

            state.isp              = isp;
            state.exhaust_velocity = ve;
            state.thrust           = F;
            state.mass_flow        = mdot;
            state.anode_efficiency = anode_efficiency;
            state.discharge_power  = discharge_power;
        end

        function vd = discharge_voltage_for_isp(isp, anode_efficiency)
        % DISCHARGE_VOLTAGE_FOR_ISP  Discharge voltage for a target Isp.
        %
        % Inverse of the exhaust-velocity relation in compute_het_state:
        %
        %   V_d = m_Xe * (g_0 * I_sp)^2 / (2 * eta_a * e)
        %
        % Inputs:
        %   isp              - target specific impulse [s], positive scalar
        %   anode_efficiency - anode efficiency eta_a in (0,1), scalar
        %
        % Output:
        %   vd - discharge voltage [V]

            arguments
                isp              (1,1) double {mustBePositive, mustBeFinite}
                anode_efficiency (1,1) double {mustBeInRange(anode_efficiency, 0, 1, "exclusive")}
            end

            G0       = hohmann_het.Propulsion.G0;
            E_CHARGE = hohmann_het.Propulsion.E_CHARGE;
            M_XE     = hohmann_het.Propulsion.M_XE;

            ve = isp * G0;                      % m/s
            vd = M_XE * ve * ve / (2.0 * anode_efficiency * E_CHARGE);
        end

        function mp = propellant_mass(m_initial, delta_v_m_s, isp)
        % PROPELLANT_MASS  Tsiolkovsky rocket equation.
        %
        %   m_p = m_0 * (1 - exp(-Delta_v / (g_0 * I_sp)))
        %
        % Inputs:
        %   m_initial   - initial spacecraft mass [kg],  positive scalar
        %   delta_v_m_s - required delta-V [m/s],        non-negative scalar
        %   isp         - specific impulse [s],           positive scalar
        %
        % All delta-V arguments in this library are m/s, matching the
        % Python and C++ APIs.
        %
        % Output:
        %   mp - propellant mass [kg]

            arguments
                m_initial   (1,1) double {mustBePositive,    mustBeFinite}
                delta_v_m_s (1,1) double {mustBeNonnegative, mustBeFinite}
                isp         (1,1) double {mustBePositive,    mustBeFinite}
            end

            G0 = hohmann_het.Propulsion.G0;
            ve = isp * G0;                      % m/s
            mp = m_initial * (1.0 - exp(-delta_v_m_s / ve));
        end

        function tb = burn_time(thrust, mass_flow, delta_v_m_s, m_initial)
        % BURN_TIME  Constant-thrust burn time for a given delta-V.
        %
        %   T_b = (m_0 / m_dot) * (1 - exp(-Delta_v / v_e))
        %
        % Inputs:
        %   thrust      - thruster force [N],      positive scalar
        %   mass_flow   - mass flow rate [kg/s],   positive scalar
        %   delta_v_m_s - required delta-V [m/s],  non-negative scalar
        %   m_initial   - initial mass [kg],        positive scalar
        %
        % All delta-V arguments in this library are m/s, matching the
        % Python and C++ APIs.
        %
        % Output:
        %   tb - burn time [s]

            arguments
                thrust      (1,1) double {mustBePositive,    mustBeFinite}
                mass_flow   (1,1) double {mustBePositive,    mustBeFinite}
                delta_v_m_s (1,1) double {mustBeNonnegative, mustBeFinite}
                m_initial   (1,1) double {mustBePositive,    mustBeFinite}
            end

            ve = thrust / mass_flow;                % m/s
            tb = (m_initial / mass_flow) * (1.0 - exp(-delta_v_m_s / ve));
        end

    end % methods (Static)
end % classdef
