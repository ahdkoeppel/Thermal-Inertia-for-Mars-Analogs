function [pos,nv] = tima_model_args(P,TData,MData,Mode,solver_opts)
%% TIMA_MODEL_ARGS
%   Build the argument lists for tima_heat_transfer, tima_heat_transfer_skin and
%   tima_full_model from the full TIMA parameter vector, so the tower fit and the
%   result plots call the forward model the same way.
%
% Syntax
%   [pos,nv] = tima_model_args(P,TData,MData,Mode,solver_opts)
%   [T_surf_C,...] = tima_heat_transfer(pos{:},nv{:});
%   T_surf_C = tima_full_model(pos{:},TData.temps_to_fit_interp,MData.ndays,nv{:},'Initialize',true);
%
% Inputs
%   P: full parameter vector (1x9), whether each entry is fitted or fixed:
%       [k_dry_std_upper, m, CH, CE, theta_k, theta_E, depth_transition,
%        k_dry_std_lower, log10(z0)]
%       CH and CE are ignored by the 'MOST' flux model; log10(z0) is ignored by 'CHCE'.
%   TData, MData: tower data structs (see tima_TI_Earth_Tower)
%   Mode: '1layer', '2layer', '2layer_fixed_depth' or '2layer_fixed_lower'
%   solver_opts: cell of extra name-value pairs for the solver, e.g.
%       {'flux_model','MOST','conductivity_model','lu2007','ref_height',3,...}
%
% Outputs
%   pos: the 22 positional solver inputs (cell)
%   nv: name-value solver inputs (cell)
%
% See also tima_TI_Earth_Tower, tima_plot_results

pos = {P(1),P(2),P(3),P(4),P(5),P(6),MData.density,MData.dt,MData.T_std,TData.air_Temp_C,TData.r_short_upper,...
    TData.r_short_lower,TData.r_long_upper,TData.windspeed_horiz_ms,MData.T_deep,MData.T_start,MData.layer_size,...
    TData.VWC_column,TData.evap_depth,TData.humidity,MData.emissivity,TData.pressure_air_Pa};
nv = {'albedo',TData.timed_albedo,'slope_angle',MData.slope_angle,'aspect_cwfromS',MData.aspect_cwfromS,...
    'solar_azimuth_cwfromS',TData.solarazimuth_cwfromS,'solar_zenith_apparent',TData.solarzenith_apparent,...
    'f_diff',TData.DF,'material',MData.material,'mantle_thickness',MData.mantle_thickness,...
    'k_dry_std_mantle',MData.k_dry_std_mantle,'roughness',10^P(9),solver_opts{:}};
if ~strcmp(Mode,'1layer')
    nv = [nv {'depth_transition',P(7),'k_dry_std_lower',P(8),'material_lower',MData.material_lower}];
end
end
