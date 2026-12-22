function [rho_particle] = tima_particle_density(material)
%% TIMA_PARTICLE_DENSITY
%   Grain (particle) density of the solid fraction for each TIMA material. Used to
%   compute porosity = 1 - rho_dry_bulk/rho_particle, which sets theta_k by default
%   in tima_TI_Earth_Tower and tima_TI_Earth_Mapping ('ThetaK','porosity').
%
% Syntax
%   rho_particle = tima_particle_density('basalt')
%
% Inputs
%   material: ['basalt' 'amorphous' 'granite' 'sandstone' 'clay' 'salt' 'ice'] (char or string)
%
% Outputs
%   rho_particle: [kg/m^3] grain density (scalar)
%
% Notes
%   Values are the d_max table the sol3ling branch added to
%   tima_conductivity_model_lu2007, moved here so that conductivity no longer
%   overrides theta_k internally. Where a site has a measured grain density, set
%   MData.particle_density; it takes precedence over this table.
%   Two values look like bulk-rock rather than grain densities and are worth checking:
%     sandstone 2400 (quartz grains are ~2650; k_solid for 'sandstone' is quartz)
%     clay 3000 (clay-mineral grains are typically ~2600-2800)
%
% Sources
%   https://www.eoas.ubc.ca/courses/eosc350/content/foundations/properties/density.htm
%
% See also tima_conductivity_model_lu2007, tima_TI_Earth_Tower
switch lower(string(material))
    case "basalt"
        rho_particle = 2980;
    case "amorphous"
        rho_particle = 2400;
    case "granite"
        rho_particle = 2670;
    case "sandstone"
        rho_particle = 2400;
    case "clay"
        rho_particle = 3000;
    case "salt"
        rho_particle = 2200;
    case "ice"
        rho_particle = 917;
    otherwise
        rho_particle = 2500;
end
end
