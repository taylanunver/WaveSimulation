function phys = computePhysics_solution(params)
% COMPUTEPHYSICS_SOLUTION
% Reference implementation for EM wave interaction at a planar interface
%
% INPUT (params struct):
%   params.freq        : Frequency [Hz]
%   params.E0          : Peak electric field amplitude
%   params.theta_i     : Incident angle [rad]
%   params.medium1     : struct with fields eps_r, mu_r, tan_delta
%   params.medium2     : struct with fields eps_r, mu_r, tan_delta
%   params.isPEC       : logical (true if medium 2 is PEC)
%
% OUTPUT (phys struct):
%   phys.n               : Refractive indices [n1 n2]
%   phys.alpha           : Attenuation constants
%   phys.Amplitudes      : [Incident Reflected Transmitted]
%   phys.Phases          : Phase shifts (rad)
%   phys.k_vecs          : Propagation direction vectors (2x3)
%   phys.hasReflection   : logical
%   phys.hasTransmission : logical

    % -------------------------------------------------
    % Constants
    % -------------------------------------------------
    eps0 = 8.854e-12;
    mu0  = 4*pi*1e-7;

    % -------------------------------------------------
    % Inputs
    % -------------------------------------------------
    freq    = params.freq;
    omega   = 2*pi*freq;
    theta_i = params.theta_i;

    phys.E0 = params.E0;

    % -------------------------------------------------
    % Medium 1
    % -------------------------------------------------
    er1 = params.medium1.eps_r;
    mur1 = params.medium1.mu_r;
    td1 = params.medium1.tan_delta;

    phys.n(1) = sqrt(er1 * mur1);

    epsc1 = eps0 * er1 * (1 - 1j*td1);
    mu1   = mu0  * mur1;

    gamma1 = 1j * omega * sqrt(mu1 * epsc1);
    phys.alpha(1) = real(gamma1);

    % -------------------------------------------------
    % Medium 2
    % -------------------------------------------------
    if params.isPEC
        % Perfect Electric Conductor
        phys.n(2) = Inf;

        phys.hasReflection   = true;
        phys.hasTransmission = false;

        GammaVal = -1;
        TauVal   = 0;

        theta_t = NaN;
        phys.alpha(2) = 0;

    else
        er2 = params.medium2.eps_r;
        mur2 = params.medium2.mu_r;
        td2 = params.medium2.tan_delta;

        phys.n(2) = sqrt(er2 * mur2);

        epsc2 = eps0 * er2 * (1 - 1j*td2);
        mu2   = mu0  * mur2;

        gamma2 = 1j * omega * sqrt(mu2 * epsc2);
        phys.alpha(2) = real(gamma2);

        % -------------------------------------------------
        % Snell's Law
        % -------------------------------------------------
        sin_t = (phys.n(1)/phys.n(2)) * sin(theta_i);

        if abs(sin_t) > 1.000001
            % Total Internal Reflection
            phys.hasReflection   = true;
            phys.hasTransmission = false;

            theta_t = NaN;
            GammaVal = 1;
            TauVal   = 0;

        else
            theta_t = asin(sin_t);

            % -------------------------------------------------
            % Fresnel Coefficient (TM / Parallel Polarization)
            % -------------------------------------------------
            num = phys.n(2)*cos(theta_i) - phys.n(1)*cos(theta_t);
            den = phys.n(2)*cos(theta_i) + phys.n(1)*cos(theta_t);

            GammaVal = num / den;
            TauVal   = 1 + GammaVal;

            % Reflection / Transmission existence checks
            phys.hasReflection   = abs(GammaVal) > 1e-4;
            phys.hasTransmission = abs(TauVal)   > 1e-4;
        end
    end

    % -------------------------------------------------
    % Amplitudes & Phases
    % -------------------------------------------------
    phys.Amplitudes = zeros(1,3);
    phys.Phases     = zeros(1,3);

    % Incident
    phys.Amplitudes(1) = 1;
    phys.Phases(1)     = 0;

    % Reflected
    phys.Amplitudes(2) = abs(GammaVal);
    phys.Phases(2)     = angle(GammaVal);

    % Transmitted
    phys.Amplitudes(3) = abs(TauVal);
    phys.Phases(3)     = angle(TauVal);

    % -------------------------------------------------
    % Propagation Direction Vectors
    % -------------------------------------------------
    phys.k_vecs = zeros(2,3);

    % Incident
    phys.k_vecs(:,1) = [cos(theta_i); sin(theta_i)];

    % Reflected
    phys.k_vecs(:,2) = [-cos(theta_i); sin(theta_i)];

    % Transmitted
    if phys.hasTransmission && ~params.isPEC
        phys.k_vecs(:,3) = [cos(theta_t); sin(theta_t)];
    end
end
