function [models,names,RESULTS] = tima_TI_Earth_Tower(TData,MData,outDIR,varargin)
%% TIMA_TI_EARTH_TOWER (Thermal Inertia for Mars Analogs)
%   Surface energy balance model for deriving thermal inertia in terrestrial sediments using diurnal
%   observations taken in the field to fit 1D multi-parameter model.
%
% Description
%   This model uses an MCMC probabilistic solver with 3-9 paramters to fit IR-image-observed
%   surface temperatures using meteorological data and surface parameters derived from
%   aerial/satellite imagery. Fitting Parameters can include any or all of: top layer bulk dry thermal
%   conductivity at a standard temperature, pore-network-connectivity parameter, Surf. ex. coef. (sensible),
%   Surf. ex. coef. (latent), Soil Moist. Inflection (conductivity) (%),
%   Soil Moist. Infl. (latent heat) (%), depth transition (m), bottom layer bulk dry thermal
%   conductivity at a standard temperature, log10 roughness length (m).
%
%   Which parameters are fitted depends on the options:
%     always:                         k-upper, m, thetaE
%     'FluxModel','CHCE' (default):   + CH, CE
%     'FluxModel','MOST':             CH and CE are not used; + log10(z0) if 'FitZ0' is true
%     'ThetaK','fit':                 + thetak (default 'porosity' fixes thetak = 1 - density/particle density)
%     'Mode','2layer':                + depth transition, k-lower
%     'Mode','2layer_fixed_depth':    + k-lower
%     'Mode','2layer_fixed_lower':    + depth transition
%   Fitted parameters always keep the order
%     [k-upper m CH CE thetak thetaE depth k-lower log10(z0)],
%   so 'FluxModel','CHCE','ThetaK','fit' reproduces the original 6-8 parameter fit.
%
% Syntax
%   [models,names] = tima_TI_Earth_Tower(TData,MData,outDIR)
%   [models,names] = tima_TI_Earth_Tower(TData,MData,outDIR,varargin)
%   [models,names] = tima_TI_Earth_Tower(TData,MData,outDIR,'Mode','1layer','Parallel',true,'SaveResults',true)
%   [models,names,results] = tima_TI_Earth_Tower(TData,MData,outDIR,'Mode','1layer','Parallel',true,'SaveResults',true,'Initialize',true,'Skin',true);
%   [models,names,results] = tima_TI_Earth_Tower(TData,MData,'X:\akoeppel\Git\Thermal-Inertia-for-Mars-Analogs\Example Data\','Mode','2layer_fixed_lower','Parallel',true,'SaveResults',true,'Initialize',true,'Skin',true,'MCMC',false,...
        % 'k_upper_min',0.05,'k_upper_max',1,'k_lower_min',0.05,...
        % 'k_lower_max',1,'m_min',0.5,'CH_min',350,...
        % 'CH_max',850,'CE_min',500,'CE_max',2000,'theta_k_min',0.2,'theta_k_max',0.7,'theta_E_min',...
        % 0.04,'theta_E_max',0.2);
%   % Monin–Obukhov fluxes with a fitted roughness length (set MData.ref_height etc. first):
%   [models,names,results] = tima_TI_Earth_Tower(TData,MData,outDIR,'MCMC',true,'FluxModel','MOST','FitZ0',true);
%to do: for vertical wind speed above a certain threshold, consider
%conditions unstable and multiply CH & CE by 2-3 (or multiply as function of
%vert. The 'MOST' FluxModel now applies a stability correction from the
%Obukhov length instead.)
%
% varargin options:
%   'ConductivityModel': mixing function between dry and wet conductivity:
%       'lu2007' (default; needs m < 1.33), 'CK2005' (Cote & Konrad; m is kappa,
%       ~0.6-4.6, so m_max defaults to 5), or 'LD2015'. (string)
%   'FitZ0': With 'FluxModel','MOST', also fit log10 of the roughness length z0,
%       starting from MData.roughness, within log10_z0_min..log10_z0_max. (default=false) (logical)
%   'FluxModel': Turbulent surface flux scheme. 'CHCE' (default) is the original
%       fitted CH/CE scheme. 'MOST' is Monin–Obukhov similarity
%       (tima_sensible_and_latent_heat_model): CH and CE are dropped from the fit,
%       and the site inputs MData.ref_height, MData.roughness, MData.z0_over_z0h
%       and MData.displacement are used instead. (string)
%   'IncreaseSampling': Option to increase sampling rate if model does not
%       converge. Increases compute time, but avoids nonconvergence. (default=false) (logical)
%   'Initialize': Option to reInitialize subsurface temperatures for each run. Increases compute time,
%       but avoids dramatic shifts with parameter optimization leading to instability. (default=false) (logical)
%   'MCMC': Option to run optimization with Markov Chain Monte Carlo
%       Simulations. If false, will run with faster but less global
%       surrogate optimization. (default=false) (logical)
%   'Mode': Fitting mode (options: '1layer', '2layer', '2layer_fixed_lower','2layer_fixed_depth'
%       -- 2Layer includes fitting of bulk dry thermal conductivity of lower
%       layer and the transition depth) (default='1layer') (string)
%   'Parallel': Run in ensemble of walkers in parallel. (default=false)
%       (logical)
%   'SaveResults': Option to save the model's output to a .mat file
%       (default=false) (logical)
%   'Skin': Option to fit surface skin temperature using Newton's method. If false, T_surf is the temperature of the
%       top layer (default=false) (logical)
%   'ThetaK': How the conductivity soil moisture inflection point is set (string):
%       'porosity' (default): fixed at 1 - MData.density/particle density, using
%           MData.particle_density if given, else tima_particle_density(MData.material)
%       'fit': fitted, starting from MData.vars_init(5) (original behavior)
%       'fixed': fixed at MData.vars_init(5)
%   Bounds (uniform priors, also used by surrogateopt): 'k_upper_min','k_upper_max',
%       'k_lower_min','k_lower_max','depth_min','depth_max' (depth_max is set to
%       sum(MData.layer_size)),'m_min','m_max','CH_min','CH_max','CE_min','CE_max',
%       'theta_k_min','theta_k_max','theta_E_min','theta_E_max',
%       'log10_z0_min' (default -4, 0.1 mm),'log10_z0_max' (default -1, 10 cm)
%
% Input Parameters
%   TData: Time data - struct of timeseries data variables (all vectors)
%       TData.air_Temp_C: [C] near surface air temperature, typically at 3
%           m AGL (1D vector)
%       TData.DF: [decimal fraction] Fraction of  Global Horizontal Irradiance (GHI)
%           or r_short_upper that is diffuse (see
%           https://github.com/sandialabs/MATLAB_PV_LIB) (1D vector)
%       TData.evap_depth: [m] Depth of the evaporation front, one value per
%           time step (a scalar is treated as constant). (1D vector)
%       TData.temps_to_fit_interp: [C] Surface temperature values to be used for
%           fitting with any data gaps filled in. (1D vector)
%       TData.timed_albedo: [decimal fraction] time variant albedo (e.g.,
%           due to wetting) for fitting surface. (1D vector)
%       TData.TIMESTAMP: datetime array associated with each table row
%           spaced by Mdata.dt [s] (1D datetime)
%       TData.humidity: [decimal fraction] array of near surface relative humidity values,
%           typically at 3m AGL TData.r_long_upper: [W/m^2] Integrated longwave radiation (4.5 to 42 μm) incident on flat
%           surface (1D vector)
%       TData.pressure_air_Pa: [Pa] station pressure, typically at 3m AGL (1D vector)
%       TData.r_long_upper: [W/m^2] Integrated longwave radiation (4500 to 42000 nm) incident on flat
%           surface (1D vector)
%       TData.r_short_lower: [W/m^2] Integrated upwelling shortwave radiation (305 to 2800 nm) from flat
%           surface (1D vector)
%       TData.r_short_upper: [W/m^2] Integrated shortwave radiation (305 to 2800 nm) incident on flat
%           surface (1D vector)
%       TData.solarazimuth_cwfromS: [degrees] Solar azimuth in degrees
%           clockwise from South, typically -180:180 or 0:360 (1D vector)
%       TData.solarzenith_apparent: [degrees] Solar zenith in degrees,
%           corrected for atmospheric refraction. (1D vector)
%       TData.VWC_column: [decimal fraction by volume] array of volumetric water content
%           for each model layer with each time step, typically
%           interpolated. (2D vector)
%       TData.windspeed_horiz_ms: [m/s] Near surface horizontal wind speed,
%           typically at 3m AGL. (1D vector)
%
%   MData: Model Data - Struct of static and model format variables
%       MData.aspect_cwfromS: [deg] mean aspect of surface of interest (scalar)
%       MData.burnin_fit: initial time length (s) to ignore in fitting (vector, default=0)
%       MData.burnin_mcmc: fraction of the chain that should be removed.
%           (scalar, default=0)
%       MData.density: [kg/m^3] Value for density of soil beneath tower.
%           (scalar)
%       MData.displacement: [m] zero-plane displacement height, 'MOST' only
%           (scalar, default=0; ~2/3 canopy height for vegetation)
%       MData.dt: [s] Time step (scalar)
%       MData.emissivity: [0-1] Weighted thermal emissivity over wavelength
%           range of sensor. (scalar)
%       MData.erf: Uncertainty as function of observed temperature (function_handle)
%       MData.fit_ind: Indecies of temps_to_fit_interp in which to apply fitting
%           to (scalar)
%       MData.k_dry_std_mantle: [W/mK] bulk dry thermal conductivty of topmost
%           mantling layer at T_std (scalar)
%       MData.layer_size: [m] List of vertical thickness for each layer
%           from top to bottom. (1D vector)
%       MData.mantle_thickness: [m] thickness of topmost mantling layer. (scalar)
%       MData.material: ['basalt' 'amorphous' 'granite' 'clay' 'salt' 'ice']  primary mineralogy at the surface (char)
%       MData.material_lower:  ['basalt' 'amorphous' 'granite' 'clay' 'salt' 'ice']  primary mineralogy at depth (char)
%       MData.minit: Vector of Initialized test variables with as many
%           randomized samples as desired for fitting, 50 is good such that
%           vector is 8xnwalkers, rows ordered as MData.vars_init. Rows for
%           parameters that are not fitted are ignored; the log10(z0) row is
%           generated here. (2D vector)
%       MData.ndays: Number of days to run initialization script for
%           (scalar)
%       MData.notes: Details to record in data structure (string)
%       MData.nstep: Number of iterations for curve fitting, 250 is good
%           (scalar)
%       MData.nvars: Number of variables being fit for; set here from the options (scalar)
%       MData.nwalkers: Number of walkers in MCMC ensemble (scalar)
%       MData.particle_density: [kg/m^3] measured grain density of the surface
%           material, used for porosity (optional; default from tima_particle_density) (scalar)
%       MData.ref_height: [m] height of the wind and air-temperature sensors, 'MOST' only
%           (scalar, default=3; typically 2-10 m)
%       MData.roughness: [m] momentum roughness length z0, 'MOST' only (scalar,
%           default=0.01). Typical values: ice/playa 1e-5–1e-4; sand 1e-4–1e-3;
%           bare fine soil 1e-3–5e-3; gravel/desert pavement 1e-3–1e-2; boulders or
%           blocky lava 1e-2–1e-1 (full table in tima_sensible_and_latent_heat_model)
%       MData.slope: [deg] mean slope angle of surface of interest (scalar)
%       MData.ThinChain: MCMC data reduction by thinning all output chains by only storing every N'th step (scalar, default=10)
%       MData.T_adj1: [index, temperature K] pair used to force column
%           temperature change at a given time point due to wetting (1D vector,
%           optional)
%       MData.T_adj2: [index, temperature K] pair used to force a second
%           column temperature change at a given time point due to wetting (1D vector,
%           optional)
%       MData.T_deep: [K] Lower boundary condition, fixed temperature (scalar)
%       MData.T_start: [K] Initial condition, list of center temperatures
%           for each layer at start of simulation (scalar)
%       MData.T_std: [K] Standard temperature; typically 300 (scalar)
%       MData.vars_init: [k-upper [W/mK], Pore network con. par. (mk) [unitless],...
%           Surf. ex. coef. (CH) [unitless], Surf. ex. coef. (CE) [unitless], Soil Moist. Infl. (thetak) [% by volume],...
%           Soil Moist. Infl. (thetaE) [% by volume], (Transition Depth [m]), (k-lower [W/mK])]
%           List of 6-8 inputs for variables to serve as either initial or fixed values. (1D vector)
%       MData.z0_over_z0h: [-] ratio of momentum to heat roughness lengths, 'MOST' only
%           (scalar, default=10; ~7-10 for vegetation, often 10 to several thousand for bare soil and rock)
%
%   out_DIR: Full path to directory for outputs (string)
%
% Output Parameters
%   models: A nvars by (nwalkers*nsteps/ThinChain) matrix with the thinned markov chains (2D vector)
%   names: array of names of fitted variables (character array)
%   RESULTS: 16th/50th/84th percentiles (MCMC) or best fit (surrogateopt) of the fitted variables
%
% Author
%    Ari Koeppel -- Copyright 2023
%
% Sources
%   Surrogate Optimization: https://www.mathworks.com/help/gads/table-for-choosing-a-solver.html
%   MCMC: Goodman & Weare (2010), Ensemble Samplers With Affine Invariance, Comm. App. Math. Comp. Sci., Vol. 5, No. 1, 65–80
%       Foreman-Mackey, Hogg, Lang, Goodman (2013), emcee: The MCMC Hammer, arXiv:1202.3665
%       https://github.com/grinsted/gwmcmc Aslak Grinsted 2015
%

format shortG
p = inputParser;
p.addRequired('TData',@isstruct);
p.addRequired('MData',@isstruct);
p.addRequired('outDIR',@ischar);
p.addParameter('Mode','1layer',@ischar);
p.addParameter('Parallel',false,@islogical);
p.addParameter('SaveResults',false,@islogical);
p.addParameter('IncreaseSampling',false,@islogical);
p.addParameter('Initialize',false,@islogical);
p.addParameter('MCMC',false,@islogical);
p.addParameter('Skin',false,@islogical);
p.addParameter('FluxModel','CHCE',@(x) any(strcmpi(x,{'CHCE','MOST'})));
p.addParameter('ConductivityModel','lu2007',@(x) any(strcmpi(x,{'lu2007','CK2005','LD2015'})));
p.addParameter('ThetaK','porosity',@(x) any(strcmpi(x,{'porosity','fit','fixed'})));
p.addParameter('FitZ0',false,@islogical);

p.addOptional('k_upper_min',0.024, @(x) isvector(x) && isnumeric(x) && (x>0));
p.addOptional('k_upper_max',3.7, @(x) isvector(x) && isnumeric(x) && (x<10) && (x>0));
p.addOptional('k_lower_min',0.024, @(x) isvector(x) && isnumeric(x) && (x>0));
p.addOptional('k_lower_max',3.7, @(x) isvector(x) && isnumeric(x) && (x<10) && (x>0));
p.addOptional('depth_min',0, @(x) isvector(x) && isnumeric(x) && (x>=0));
p.addOptional('depth_max',5, @(x) isvector(x) && isnumeric(x) && (x<=10) && (x>0));
p.addOptional('m_min',0.01, @(x) isvector(x) && isnumeric(x) && (x>=0));
p.addOptional('m_max',1.3, @(x) isvector(x) && isnumeric(x) && (x<=10) && (x>0));
p.addOptional('CH_min',1, @(x) isvector(x) && isnumeric(x) && (x>=0));
p.addOptional('CH_max',1000, @(x) isvector(x) && isnumeric(x) && (x>0));
p.addOptional('CE_min',1, @(x) isvector(x) && isnumeric(x) && (x>=0));
p.addOptional('CE_max',10000, @(x) isvector(x) && isnumeric(x) && (x>0));
p.addOptional('theta_k_min',0.05, @(x) isvector(x) && isnumeric(x) && (x>=0) && (x<1));
p.addOptional('theta_k_max',0.9, @(x) isvector(x) && isnumeric(x) && (x<=1) && (x>0));
p.addOptional('theta_E_min',0.01, @(x) isvector(x) && isnumeric(x) && (x>=0) && (x<1));
p.addOptional('theta_E_max',0.75, @(x) isvector(x) && isnumeric(x) && (x<=1) && (x>0));
p.addOptional('log10_z0_min',-4, @(x) isscalar(x) && isnumeric(x));
p.addOptional('log10_z0_max',-1, @(x) isscalar(x) && isnumeric(x));
p.parse(TData, MData, outDIR, varargin{:});
UsingDefaults = p.UsingDefaults;
p=p.Results;
Mode = p.Mode;
Parallel= p.Parallel;
SaveResults = p.SaveResults;
MData.fit_ind = MData.fit_ind(ceil(MData.burnin_fit/MData.dt):end);
Initialize = p.Initialize;
IncreaseSampling = p.IncreaseSampling;
Skin = p.Skin;
MCMC = p.MCMC; %Option to use MCMC or Surrogate Opt
FluxModel = upper(char(p.FluxModel)); % 'CHCE' or 'MOST'
k_models = {'lu2007','CK2005','LD2015'};
ConductivityModel = k_models{strcmpi(k_models,p.ConductivityModel)};
ThetaK = lower(char(p.ThetaK));
FitZ0 = p.FitZ0;
k_upper_min = p.k_upper_min(:);
k_upper_max = p.k_upper_max(:);
k_lower_min = p.k_lower_min(:);
k_lower_max = p.k_lower_max(:);
depth_min = p.depth_min(:);
depth_max = sum(MData.layer_size);%p.depth_max(:);
m_min = p.m_min(:);
m_max = p.m_max(:);
CH_min = p.CH_min(:);
CH_max = p.CH_max(:);
CE_min = p.CE_min(:);
CE_max = p.CE_max(:);
theta_k_min = p.theta_k_min(:);
theta_k_max = p.theta_k_max(:);
theta_E_min = p.theta_E_min(:);
theta_E_max = p.theta_E_max(:);
log10_z0_min = p.log10_z0_min;
log10_z0_max = p.log10_z0_max;
if strcmp(ConductivityModel,'CK2005') && any(strcmp(UsingDefaults,'m_max'))
    m_max = 5; % Cote & Konrad kappa reaches ~4.6 for gravel and coarse sand
end
if strcmp(ConductivityModel,'lu2007') && m_max >= 1.33
    error('tima_TI_Earth_Tower: the lu2007 conductivity model needs m < 1.33 (m_max = %g).',m_max)
end

%% Site inputs for the MOST flux model (defaults when MData does not set them)
site_defaults = struct('ref_height',3,'roughness',0.01,'z0_over_z0h',10,'displacement',0);
for f = fieldnames(site_defaults)'
    if ~isfield(MData,f{1}) || isempty(MData.(f{1}))
        MData.(f{1}) = site_defaults.(f{1});
        if strcmp(FluxModel,'MOST') && ~strcmp(f{1},'displacement')
            warning('tima_TI_Earth_Tower: MData.%s not set; using %g for the MOST flux model.',f{1},site_defaults.(f{1}))
        end
    end
end

%% Parameter set
% Every run shares one full parameter vector
%   P = [k_upper, m, CH, CE, theta_k, theta_E, depth_transition, k_lower, log10(z0)]
% and the options choose which entries are fitted (free) and which stay fixed.
all_names = {'k-dry-300-upper (W/mK)' 'Pore network con. par. (mk)' 'Surf. ex. coef. (CH)' 'Surf. ex. coef. (CE)' ...
    'Soil Moist. Infl. (thetak) (%)' 'Soil Moist. Infl. (thetaE) (%)' 'Depth Transition (m)' 'k-dry-300-lower (W/mK)' ...
    'log10 roughness length z0 (m)'};
vi = NaN(1,8);
vi(1:min(8,numel(MData.vars_init))) = MData.vars_init(1:min(8,numel(MData.vars_init)));
P0 = [vi log10(MData.roughness)]; % initial values of free entries and values of fixed ones
free = false(1,9);
free([1 2 6]) = true; % k-upper, m, thetaE
if strcmp(FluxModel,'CHCE'), free([3 4]) = true; end % CH, CE
switch Mode
    case '1layer'
    case '2layer', free([7 8]) = true;
    case '2layer_fixed_depth', free(8) = true; % depth from vars_init(7); MCMC now works here because the prior uses the same bounds as surrogateopt
    case '2layer_fixed_lower', free(7) = true;
    otherwise, error('Mode entered does not match available options.')
end
switch ThetaK
    case 'porosity' % theta_k = porosity from the site's measured bulk density
        if isfield(MData,'particle_density') && ~isempty(MData.particle_density) && ~isnan(MData.particle_density)
            rho_particle = MData.particle_density;
        else
            rho_particle = tima_particle_density(MData.material);
        end
        P0(5) = 1-MData.density/rho_particle;
        if P0(5) <= 0 || P0(5) >= 1
            error('tima_TI_Earth_Tower: porosity from density %g and particle density %g kg/m^3 is %g. Set MData.particle_density or use ''ThetaK'',''fit''.',MData.density,rho_particle,P0(5))
        end
        thetak_note = sprintf('fixed: porosity = 1 - %0.0f/%0.0f kg/m^3',MData.density,rho_particle);
    case 'fit'
        free(5) = true;
        thetak_note = 'fitted';
    case 'fixed'
        thetak_note = 'fixed: MData.vars_init(5)';
end
if FitZ0
    if strcmp(FluxModel,'MOST')
        free(9) = true;
    else
        warning('tima_TI_Earth_Tower: ''FitZ0'' applies only to ''FluxModel'',''MOST''; ignored.')
    end
end
free_idx = find(free);
if any(isnan(P0(free_idx)))
    error('tima_TI_Earth_Tower: MData.vars_init has no value for: %s',strjoin(all_names(free_idx(isnan(P0(free_idx)))),', '))
end
if strcmp(FluxModel,'MOST') % MOST needs the sensors well above the roughness elements
    log10_z0_limit = log10((MData.ref_height-MData.displacement)/10);
    if (FitZ0 && log10_z0_max > log10_z0_limit) || (~FitZ0 && P0(9) > log10_z0_limit)
        error('tima_TI_Earth_Tower: z0 must stay below (ref_height - displacement)/10 = %g m for MOST.',10^log10_z0_limit)
    end
end
lb_all = [k_upper_min m_min CH_min CE_min theta_k_min theta_E_min depth_min k_lower_min log10_z0_min];
ub_all = [k_upper_max m_max CH_max CE_max theta_k_max theta_E_max depth_max k_lower_max log10_z0_max];

% Initial walker positions: MData.minit rows follow vars_init; the log10(z0) row is drawn here
nw = size(MData.minit,2);
minit_all = NaN(9,nw);
nr = min(8,size(MData.minit,1));
minit_all(1:nr,:) = MData.minit(1:nr,:);
rs = RandStream('mt19937ar','Seed',49); % For reproducibility, as in the prep scripts
minit_all(9,:) = min(max(P0(9)+0.1*randn(rs,1,nw),log10_z0_min+0.01),log10_z0_max-0.01);

names = all_names(free_idx);
MData.minit = minit_all(free_idx,:);
MData.lbound = lb_all(free_idx);
MData.ubound = ub_all(free_idx);
MData.nvars = numel(free_idx);

% Forward model: free parameters in, modeled surface temperature out
solver_opts = {'flux_model',FluxModel,'conductivity_model',ConductivityModel,'ref_height',MData.ref_height,...
    'z0_over_z0h',MData.z0_over_z0h,'displacement',MData.displacement};
P_fixed = P0;
MData.P_fixed = P_fixed; % stored so tima_plot_results rebuilds the same model
MData.free_idx = free_idx;
MData.solver_opts = solver_opts;
formod = @(FitVar) tower_formod(FitVar,P_fixed,free_idx,TData,MData,Mode,solver_opts,IncreaseSampling,Initialize,Skin);

%% Optimiztion
if MCMC == 1
    logPfuns = {@(theta)tima_ln_prior(theta,'lbound',MData.lbound,'ubound',MData.ubound) @(theta)tima_logPfun_chi2v(TData.temps_to_fit_interp(MData.fit_ind),tima_formod_subset(theta,MData.fit_ind,formod),MData.erf(TData.temps_to_fit_interp(MData.fit_ind)))};

    %% Run emcee
    % ***************
    % Named Parameter-Value pairs:
    %   'StepSize': unit-less stepsize (default=2.5).
    %   'ThinChain': Thin all the chains by only storing every N'th step (default=10)
    %   'ProgressBar': Show a text progress bar (default=true)
    %   'Parallel': Run in ensemble of walkers in parallel. (default=false)
    %   'BurnIn': fraction of the chain that should be removed. (default=0)
    % ***************
    % – rejection rate is how often the new parameters are accepted. If this is far from ~30% (meaning inefficient), change the proposal step size (sigma),
    %e.g., rej rate too big , make step size smaller, if too small, make step size bigger
    tic
    [models,LogPs]=gwmcmc(MData.minit,logPfuns,MData.nwalkers*MData.nstep,'BurnIn',MData.burnin_mcmc,'Parallel',Parallel,'ThinChain',MData.ThinChain);
    elapsedTime = toc
    if (size(models,1)<size(models,2))&&(ismatrix(models)), models=models'; end
    if ndims(models)==3
        models=models(:,:)';
    end
    M=size(models,2);
    for r=1:M
        quant=quantile(models(:,r),[0.16,0.5,0.84]);
        RESULTS(:,r) = quant;
    end
    fval = tima_fval_chi2v(TData.temps_to_fit_interp(MData.fit_ind),tima_formod_subset(RESULTS(2,:),MData.fit_ind,formod),MData.erf(TData.temps_to_fit_interp(MData.fit_ind)),MData.nvars);
    Cp_std = tima_specific_heat_model_DV1963(MData.density,MData.density,300,MData.material);
    TI =  sqrt(RESULTS(2,1)*MData.density*Cp_std);
    TIp = sqrt(RESULTS(3,1)*MData.density*Cp_std);
    TIm = sqrt(RESULTS(1,1)*MData.density*Cp_std);
    % Make corner Plot
    % ***************
    % NAMED PARAMETERS:
    %   range: Restrict visual limits to central [99.5] percentile.
    %   names: A cell of strings with labels for each parameter in m.
    %   ks: enable kernel smoothing density instead of histograms [false]
    %   support: a 2xM matrix with upper and lower limits.
    %   ess: effective sample size. [default: auto-determine ess using EACORR.]
    %        - used to adjust bandwidth estimates in kernel density estimates.
    %   scatter: show scatter plot instead of 2d-kernel density estimate [true if #points<2000].
    %   fullmatrix: display upper corner of plotmatrix. [false]
    %   color: A color-theme for the plot. [.5 .5 .5].
    %   grid: show grid. [false].
    % ***************
    figure
    olive = [110/255,117/255,14/255];
    [~,RESULTS] = tima_ecornerplot(models,'color',olive,'names',names,'grid',true,'ks',true);

    % Print Log File
    c = fix(clock);
    fname = sprintf('tima_output_%02.0f%02.0f-%s.txt',c(4),c(5),date);
    if SaveResults == true
        save(fullfile(outDIR, [fname(1:end-4) '_output.mat']),'models','names','RESULTS','P_fixed','free_idx','solver_opts')
    end
    fid = fopen(fullfile(outDIR, fname), 'wt');
    if fid == -1
      error('Cannot open log file.');
    end
    fprintf(fid,'1D thermal model results considering one location (note: %s).\nDatetime: %s Runtime: %0.1f s\n',MData.notes,fname(13:end-4),elapsedTime);
    if MCMC == true
      fprintf(fid,'Markov Chain Monte Carlo Optimization');
    end
    if Skin == true
        fprintf(fid,' with Skin fitting.\n');
    else
        fprintf(fid,'.\n');
    end
    fprintf(fid,'Time step (s): %0.0f\nNsteps: %0.0f\nNwalkers: %0.0f\n# of Layers: %0.0f, Top Layer Size (m):  %0.4f, Mantle Thickness (m): %0.4f, k-dry-300-mantle (W/mK): %0.4f\n',MData.dt,MData.nstep,MData.nwalkers,length(MData.layer_size),MData.layer_size(1),MData.mantle_thickness,MData.k_dry_std_mantle);
    print_model_setup(fid,Mode,FluxModel,ConductivityModel,MData,P0,free_idx,all_names,thetak_note);
    fprintf(fid,'Initial Inputs:\n');
    for i = 1:MData.nvars
        fprintf(fid,'%s = %0.4f\n',names{:,i},P0(free_idx(i)));
    end
    fprintf(fid,'Goodness of fit: %0.2f\n',fval);
    fprintf(fid,'RESULTS [16th pctl, 50th pctl, 84th pctl]:\n');
    for i = 1:MData.nvars
        fprintf(fid,'%s = %0.4f, %0.4f, %0.4f\n',names{:,i},RESULTS(:,i));
    end
    fprintf(fid,'TI = %0.4f, %0.4f, %0.4f\n',TIm,TI,TIp);
    fclose(fid);

    tima_plot_results(TData,MData,RESULTS(2,:),names,'Mode',Mode,'Skin',Skin);
else
    Nsteps = 250;
    opts = optimoptions('surrogateopt','InitialPoints',MData.minit,'UseParallel',Parallel,'MaxFunctionEvaluations',Nsteps);
    Obj = @(theta) tima_fval_chi2v(TData.temps_to_fit_interp(MData.fit_ind),tima_formod_subset(theta,MData.fit_ind,formod),MData.erf(TData.temps_to_fit_interp(MData.fit_ind)),MData.nvars);
    problem = struct('solver','surrogateopt','lb',MData.lbound,'ub',MData.ubound,'objective',Obj,'options',opts) ;
    tic
    [RESULTS_holder,fval] = surrogateopt(problem);
    elapsedTime = toc;
    RESULTS = RESULTS_holder(:)';
    models = [];
    Cp_std = tima_specific_heat_model_DV1963(MData.density,MData.density,300,MData.material);
    TI =  sqrt(RESULTS(1)*MData.density*Cp_std);

    % Print Log File
    c = fix(clock);
    fname = sprintf('tima_output_%02.0f%02.0f-%s.txt',c(4),c(5),date);
    if SaveResults == true
        save(fullfile(outDIR, [fname(1:end-4) '_output.mat']),'names','RESULTS','P_fixed','free_idx','solver_opts')
    end
    fid = fopen(fullfile(outDIR, fname), 'wt');
    if fid == -1
      error('Cannot open log file.');
    end
    fprintf(fid,'1D thermal model results considering one location (note: %s).\nDatetime: %s Runtime: %0.1f s\n',MData.notes,fname(13:end-4),elapsedTime);
    if MCMC == false
      fprintf(fid,'Surrogate Optimization');
    end
    if Skin == true
        fprintf(fid,' with Skin fitting.\n');
    else
        fprintf(fid,'.\n');
    end
    fprintf(fid,'Time step (s): %0.0f\nNsteps: %0.0f\nNwalkers: %0.0f\n# of Layers: %0.0f, Top Layer Size (m):  %0.4f, Mantle Thickness (m): %0.4f, k-dry-300-mantle (W/mK): %0.4f\n',MData.dt,Nsteps,MData.nwalkers,length(MData.layer_size),MData.layer_size(1),MData.mantle_thickness,MData.k_dry_std_mantle);
    print_model_setup(fid,Mode,FluxModel,ConductivityModel,MData,P0,free_idx,all_names,thetak_note);
    fprintf(fid,'Initial Inputs:\n');
    for i = 1:MData.nvars
        fprintf(fid,'%s = %0.4f\n',names{:,i},P0(free_idx(i)));
    end
    fprintf(fid,'Goodness of fit: %0.2f\n',fval);
    fprintf(fid,'RESULTS:\n');
    for i = 1:MData.nvars
        fprintf(fid,'%s = %0.4f\n',names{:,i},RESULTS(i));
    end
    fprintf(fid,'TI = %0.4f\n',TI);
    fclose(fid);

    tima_plot_results(TData,MData,RESULTS,names,'Mode',Mode,'Skin',Skin);
end
end

function [T_surf_C] = tower_formod(FitVar,P,free_idx,TData,MData,Mode,solver_opts,IncreaseSampling,Initialize,Skin)
% Forward model for the fit: place the fitted values into the full parameter vector and run tima_full_model
P(free_idx) = FitVar;
[pos,nv] = tima_model_args(P,TData,MData,Mode,solver_opts);
T_surf_C = tima_full_model(pos{:},TData.temps_to_fit_interp,MData.ndays,nv{:},...
    'IncreaseSampling',IncreaseSampling,'Initialize',Initialize,'Skin',Skin);
end

function print_model_setup(fid,Mode,FluxModel,ConductivityModel,MData,P0,free_idx,all_names,thetak_note)
% Log the model configuration and every fixed parameter that the chosen setup uses
fprintf(fid,'Mode: %s, Flux model: %s, Conductivity model: %s\n',Mode,FluxModel,ConductivityModel);
used = [1 2 5 6];
if strcmp(FluxModel,'CHCE')
    used = [used 3 4];
else
    used = [used 9];
    fprintf(fid,'MOST site inputs: reference height (m) = %0.3f, z0/z0h = %0.2f, displacement (m) = %0.3f\n',MData.ref_height,MData.z0_over_z0h,MData.displacement);
end
if ~strcmp(Mode,'1layer'), used = [used 7 8]; end
fixed_idx = setdiff(sort(used),free_idx);
if ~isempty(fixed_idx)
    fprintf(fid,'Fixed Inputs:\n');
end
for i = fixed_idx
    if i == 5
        fprintf(fid,'%s = %0.4f (%s)\n',all_names{i},P0(i),thetak_note);
    elseif i == 9
        fprintf(fid,'%s = %0.4f (z0 = %0.5f m)\n',all_names{i},P0(i),10^P0(i));
    else
        fprintf(fid,'%s = %0.4f\n',all_names{i},P0(i));
    end
end
end
