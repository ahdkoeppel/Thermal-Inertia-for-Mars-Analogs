function [q_sensible,q_latent,soil_RH,diagnostics] = tima_sensible_and_latent_heat_model(theta_E,windspeed_horiz,air_temp_K,T_surf_K,pressure_air_Pa,RH,soil_VWC,varargin)
% TIMA_SENSIBLE_AND_LATENT_HEAT_MODEL
%   Compute turbulent sensible and latent heat fluxes at the surface, plus
%   an effective soil-relative-humidity metric, using Monin–Obukhov similarity
%   theory (MOST; Bonan 2014 §§14.6–14.7) and a soil-moisture–limited evaporation
%   parameterization (Mahfouf & Noilhan 1991; Tran 2016).
%
%   This is the optional 'MOST' turbulent flux scheme. The default scheme in
%   tima_heat_transfer / tima_heat_transfer_skin ('flux_model','CHCE') is the
%   original fitted-coefficient pair tima_sensible_heat_model (CH) and
%   tima_latent_heat_model_LP1992 (CE). MOST replaces CH and CE with site
%   inputs (reference height, roughness length z0, z0/z0h ratio, displacement).
%
% Syntax
%   [q_sensible, q_latent, soil_RH] = ...
%       tima_sensible_and_latent_heat_model( ...
%           theta_E, windspeed_horiz, air_temp_K, T_surf_K, ...
%           pressure_air_Pa, RH, soil_VWC, ...
%           'ref_height', h, 'roughness', z0, 'z0_over_z0h', 10, ...
%           'displacement', d, 'mo_iterations', 5)
%
%   [...] = tima_sensible_and_latent_heat_model(..., opts)
%       opts is a struct with the same field names as the name-value pairs.
%       The solvers use this form so that inputParser runs once per model run
%       rather than once per time step; fields are not validated here.
%
%   [q_sensible, q_latent, soil_RH, diagnostics] = ...
%       also returns u_star, Obukhov_L, zeta, r_ah and the bulk transfer
%       coefficient C_H (= 1/(r_ah*U)) at the final iteration.
%
% Method
%   1. Start from neutral stability (psi_m = psi_h = 0).
%   2. Repeat 'mo_iterations' times (default 5; on the WH2022 tower data 4 iterations
%      are within 0.025 C of the converged surface temperature and 5 within 0.01 C):
%        u*   = k U / (ln(z/z0) - psi_m(zeta))                     (Bonan 14.16)
%        r_ah = (ln(z/z0h) - psi_h(zeta)) / (k u*)                 (Bonan 14.33)
%        H    = rho cp (T_surf - theta_air) / r_ah     [upward +]
%        E    = rho beta (q_sat(T_surf) - q_air) / r_ah [upward +]
%        L    = -u*^3 theta_v / (k g (H/(rho cp) + 0.61 theta E/rho))  (Bonan 14.20)
%        zeta = z/L, bounded to [zeta_min, zeta_max]
%   3. Recompute the fluxes with the final psi functions.
%   The psi(z0/L) terms are neglected (z0/L << z/L). Vapor uses the same
%   roughness length and stability function as heat (z0q = z0h, psi_w = psi_h).
%
%   Stability functions
%     Unstable (zeta < 0): Businger–Dyer integrated forms (Paulson 1970;
%       Bonan 14.26–14.27). zeta is bounded below at zeta_min = -5, roughly the
%       limit of the surface-layer data the forms were fitted to (Högström 1988);
%       below it free convection dominates and the 0.5 m/s wind floor stands in
%       for convective gustiness.
%     Stable (zeta >= 0): Beljaars & Holtslag (1991), which grows much more
%       slowly than the linear -5*zeta Businger–Dyer form, so night-time
%       exchange is reduced without shutting off. zeta is bounded above at
%       zeta_max = 10 (the range of the Cabauw data used to fit the form).
%
% Sign convention
%   Both outputs are positive TOWARD the surface (energy gained by the ground),
%   matching q_rad and q_G in the solvers. A surface warmer than the air gives
%   q_sensible < 0; evaporation gives q_latent < 0. Inside the function H and E
%   are positive upward, which is the convention the Obukhov length requires.
%
% Inputs
%   theta_E           [m^3/m^3] — Latent heat soil moisture inflection point. If
%                                  soil_VWC <= theta_E, evaporation is reduced by
%                                  beta = 1/4*(1-cos(pi*VWC/theta_E))^2 (Tran 2016).
%   windspeed_horiz   [m/s]     — Horizontal wind speed at ref_height (floored at 0.5).
%   air_temp_K        [K]       — Air temperature at ref_height.
%   T_surf_K          [K]       — Surface (ground or skin) temperature.
%   pressure_air_Pa   [Pa]      — Station pressure.
%   RH                [0–1]     — Relative humidity at ref_height.
%   soil_VWC          [m^3/m^3] — Volumetric water content of the evaporating
%                                  layer (the solvers pass the mean over the
%                                  layers above the evaporation front).
%
% Name–Value Pair Inputs (site inputs; see ranges below)
%   'ref_height'      [m]   — Height of the wind and air-temperature sensors
%                              above ground; default = 3.
%   'roughness'       [m]   — Aerodynamic roughness length for momentum z0;
%                              default = 0.01.
%   'z0_over_z0h'     [-]   — Ratio of momentum to heat roughness lengths;
%                              default = 10 (kB^-1 = ln(10) = 2.3).
%   'displacement'    [m]   — Zero-plane displacement height d; default = 0.
%   'mo_iterations'   [-]   — Number of u*/L/psi iterations; default = 5.
%   Requires (ref_height - displacement) >= 10*roughness; the solvers check this.
%
% Typical site-input ranges (order of magnitude; measure or fit z0 where possible)
%   Roughness length z0 (Wieringa 1993; Stull 1988; Brutsaert 1982):
%     ice, mud flats, smooth playa .................. 1e-5 – 1e-4 m
%     snow ........................................... 1e-4 – 1e-3 m
%     sand sheets, dunes, sand desert ................ 1e-4 – 1e-3 m
%     bare fine-grained soil or regolith ............. 1e-3 – 5e-3 m
%     gravel, pebble lag, desert pavement ............ 1e-3 – 1e-2 m
%     cobbles and boulders, blocky or rough lava ..... 1e-2 – 1e-1 m
%     short grass 1e-3 – 1e-2 m; tall grass and crops 0.04 – 0.2 m
%     (Fitting log10(z0) is available in tima_TI_Earth_Tower with 'FitZ0',true.)
%   z0/z0h, where kB^-1 = ln(z0/z0h):
%     vegetated, permeable-rough surfaces: ~7–10 (kB^-1 ~ 2–2.3;
%       Garratt & Hicks 1973; Bonan 2014)
%     bare soil, desert, rock and other bluff-rough surfaces: much larger and
%       variable, roughly 10 to several thousand (kB^-1 ~ 2.3–8), increasing
%       with the roughness Reynolds number (Brutsaert 1982; Verhoef et al. 1997;
%       Yang et al. 2008)
%   ref_height: sensor height on the tower, typically 2–10 m.
%   displacement: 0 for bare ground; about 2/3 of canopy height for vegetation.
%
% Outputs
%   q_sensible        [W/m^2]   — Sensible heat flux, positive toward the surface.
%   q_latent          [W/m^2]   — Latent heat flux, positive toward the surface.
%   soil_RH           [0–1]     — Effective soil relative humidity: RH if
%                                  q_sat_surf <= q_air, otherwise beta.
%   diagnostics       struct    — u_star, Obukhov_L, zeta, r_ah, C_H.
%
% References
%   Beljaars, A.C.M., & Holtslag, A.A.M. (1991). Flux parameterization over
%     land surfaces for atmospheric models. J. Appl. Meteorol., 30, 327–341.
%   Bonan, G. B. (2014). Ecological Climatology, 3rd ed., Chapter 14.
%   Brutsaert, W. (1982). Evaporation into the Atmosphere. Reidel.
%   Garratt, J.R., & Hicks, B.B. (1973). Momentum, heat and water vapour
%     transfer to and from natural and artificial surfaces. Q. J. R. Meteorol. Soc., 99, 680–687.
%   Högström, U. (1988). Non-dimensional wind and temperature profiles in the
%     atmospheric surface layer: a re-evaluation. Bound.-Layer Meteorol., 42, 55–78.
%   Mahfouf, J.-F., & Noilhan, J. (1991). Comparative study of various
%     formulations of evaporations from bare soil using in situ data. J. Appl. Meteorol., 30, 1354–1365.
%   Paulson, C.A. (1970). The mathematical representation of wind speed and
%     temperature profiles in the unstable atmospheric surface layer. J. Appl. Meteorol., 9, 857–861.
%   Stull, R.B. (1988). An Introduction to Boundary Layer Meteorology. Kluwer.
%   Tran, H. (2016). Evaporation parameterization over various soil moistures.
%   Verhoef, A., De Bruin, H.A.R., & Van Den Hurk, B.J.J.M. (1997). Some
%     practical notes on the parameter kB^-1 for sparse vegetation. J. Appl. Meteorol., 36, 560–572.
%   Wieringa, J. (1993). Representative roughness parameters for homogeneous
%     terrain. Bound.-Layer Meteorol., 63, 323–363.
%   Yang, K., et al. (2008). Turbulent flux transfer over bare-soil surfaces:
%     characteristics and parameterization. J. Appl. Meteorol. Climatol., 47, 276–290.
%
% See also tima_psaturationpa_Sonntag1994, tima_sensible_heat_model,
%   tima_latent_heat_model_LP1992, tima_heat_transfer

% Options: a struct (fast path used inside the solvers' time loops) or name–value pairs
if numel(varargin)==1 && isstruct(varargin{1})
    opt = varargin{1};
else
    p = inputParser;
    p.addParameter('ref_height', 3, @(x) isnumeric(x) && isscalar(x) && x>0);
    p.addParameter('roughness', 0.01, @(x) isnumeric(x) && isscalar(x) && x>0);
    p.addParameter('z0_over_z0h', 10, @(x) isnumeric(x) && isscalar(x) && x>=1);
    p.addParameter('displacement', 0, @(x) isnumeric(x) && isscalar(x) && x>=0);
    p.addParameter('mo_iterations', 5, @(x) isnumeric(x) && isscalar(x) && x>=1);
    p.parse(varargin{:});
    opt = p.Results;
end
zeta_min = -5;  % lower bound on zeta (unstable); see header
zeta_max = 10;  % upper bound on zeta (stable); see header

%Some physical constants
vonKarman = 0.4;
gravity = 9.81; % m/s2
Cp_air = 1013;%J/(kg⋅K), Evett in Warrick 2002
R = 8.31446; %J/(K·mol), gas constant
Md = 0.0289652; % kg/mol, Dry air
Mv = 0.018016; % kg/mol, H2O
L_H2O = (2.501-2.37e-3*(T_surf_K-273.15))*10^6;%J/kg, latent heat of evaporation  - Evett in Warrick 2002

% Atmospheric conditions
windspeed_horiz(windspeed_horiz<0.5)=0.5; %m/s, lower limit on measureable wind speed
theta_air = air_temp_K+gravity/Cp_air*opt.ref_height; %Potential temperature of the air referenced to the surface (dry adiabatic lapse rate)
Psat_air = tima_psaturationpa_Sonntag1994(air_temp_K); %Pa
Pv = Psat_air*RH; %Pa, Part Press vapor in air
if isempty(pressure_air_Pa)
    rho_air = 1.291-0.00418*(air_temp_K-273.15); %kg/m^3, Evett in Warrick 2002
else
    Pd = pressure_air_Pa - Pv; %Pa, Part Press dry air
    % Ideal Gas Law
    rho_air = (Pd*Md+Pv*Mv)/(R*air_temp_K); %kg/m^3, accounting for humid air
end
Psat_surf = tima_psaturationpa_Sonntag1994(T_surf_K); %Pa
q_air = Mv/Md*Pv/(pressure_air_Pa-(1-Mv/Md)*Pv); %kgh2o/kg dry_air, Specific Humidity Air
q_sat_surf = Mv/Md*Psat_surf/(pressure_air_Pa-(1-Mv/Md)*Psat_surf); %kgh2o/kg dry_air, Specific Humidity Surf (saturation value at surf temp)
theta_v = theta_air*(1+0.61*q_air); %K, virtual potential temperature of the air

%% Soil moisture limit on evaporation
if soil_VWC <= theta_E % theta_E is max amount a soil will hold if exposed to a constant mist, Mahfouf & Noilhan, 1991, Tran 2016 calls VWC_Sat the evaporation-rate reduction point
   beta = 1/4*(1-cos(soil_VWC/theta_E*pi))^2; % Tran 2016 beta is the resistence to evaporation in top cm resulting from changing water content
else
   beta = 1; %No resistence when saturated
end
if q_sat_surf<=q_air
   soil_RH = RH;
   dq = 0; %No evaporation (condensation is not modeled)
else
   soil_RH = beta; % Theoretical "relative humidity" within soil, Pct by vol, Lee & Pielke 1992 + Tran, 2016
   dq = beta*(q_sat_surf-q_air); %kg/kg, moisture-limited humidity difference
end

%% Monin–Obukhov iteration
% Nondimensional heights from roughness lengths
z = opt.ref_height-opt.displacement;
log_zm = log(z/opt.roughness);
log_zh = log(z/(opt.roughness/opt.z0_over_z0h)); % z0h = z0/(z0/z0h); vapor uses the same length
dT = T_surf_K-theta_air; %K, positive when the surface is warmer than the air
psi_m = 0; psi_h = 0; zeta = 0; Obukhov_L = Inf; % neutral first guess
for iter = 1:opt.mo_iterations
    u_star = vonKarman*windspeed_horiz/(log_zm-psi_m); % Friction velocity (Bonan 14.16)
    r_ah = (log_zm-psi_m)*(log_zh-psi_h)/(vonKarman^2*windspeed_horiz); % s/m, aerodynamic resistance to heat and vapor (Bonan 14.33)
    H_up = rho_air*Cp_air*dT/r_ah; %W/m^2, sensible heat flux, positive upward
    E_up = rho_air*dq/r_ah; %kg/m^2/s, evaporation rate, positive upward
    buoyancy_flux = H_up/(rho_air*Cp_air)+0.61*theta_air*E_up/rho_air; %K m/s, kinematic virtual heat flux, positive upward
    Obukhov_L = -u_star^3*theta_v/(vonKarman*gravity*buoyancy_flux); % Obukhov length (Bonan 14.20); L < 0 when the surface heats the air
    zeta = min(max(z/Obukhov_L,zeta_min),zeta_max); % Stability parameter (Bonan 14.19), bounded
    [psi_m,psi_h] = stability_functions(zeta);
end
% Fluxes with the final stability correction
u_star = vonKarman*windspeed_horiz/(log_zm-psi_m);
r_ah = (log_zm-psi_m)*(log_zh-psi_h)/(vonKarman^2*windspeed_horiz);
H_up = rho_air*Cp_air*dT/r_ah;
E_up = rho_air*dq/r_ah;

q_sensible = -H_up; %W/m^2, positive toward the surface
q_latent = -L_H2O*E_up; %W/m^2, positive toward the surface

if nargout > 3
    diagnostics = struct('u_star',u_star,'Obukhov_L',Obukhov_L,'zeta',zeta,'r_ah',r_ah,'C_H',1/(r_ah*windspeed_horiz));
end
end

function [psi_m,psi_h] = stability_functions(zeta)
% Integrated stability functions for momentum (psi_m) and heat/vapor (psi_h)
if zeta < 0 % unstable: Businger–Dyer / Paulson 1970 (Bonan 14.26 and 14.27)
    x = (1-16*zeta)^0.25;
    psi_m = 2*log((1+x)/2)+log((1+x^2)/2)-2*atan(x)+pi/2;
    psi_h = 2*log((1+x^2)/2);
else % stable: Beljaars & Holtslag 1991 (a = 1, b = 2/3, c = 5, d = 0.35)
    a = 1; b = 2/3; c = 5; d = 0.35;
    psi_m = -(a*zeta+b*(zeta-c/d)*exp(-d*zeta)+b*c/d);
    psi_h = -((1+2/3*a*zeta)^1.5+b*(zeta-c/d)*exp(-d*zeta)+b*c/d-1);
end
end
