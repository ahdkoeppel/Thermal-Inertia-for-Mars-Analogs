% Synthetic recovery test for tima_TI_Earth_Mapping after the sol3ling edits:
% two pixels generated with known k under each flux scheme, then mapped back.
here = fileparts(mfilename('fullpath'));          % dev_tests/sol3ling
root = fileparts(fileparts(here));                % repository root
out  = fullfile(tempdir,'tima_sol3ling_tests');   % test outputs stay outside the repo
if ~exist(out,'dir'), mkdir(out); end
addpath(root, fullfile(root,'formod'), fullfile(root,'ext'), fullfile(root,'mcmc'));
S = load(fullfile(root,'Example Data','WH2022Inputs.mat'));
T = S.TData; M = S.MData;
M.slope_angle = 0; M.aspect_cwfromS = 0;
M.ref_height = 3; M.roughness = 0.003; M.z0_over_z0h = 10; M.displacement = 0;
flights = T.TIMESTAMP(1440 + (360:90:1080));          % 9 mosaics through day 2
M.UAV_flight_times = flights;
M.col_min = 1; M.col_max = 2; M.workers = 2; M.nstep = 40;
M.minit = M.minit(:,1:6);
M.erf = @(x) 0.5*ones(size(x));
k_true = [0.17 0.30];
theta_k = 1 - M.density/tima_particle_density(M.material);
[~,fi] = ismember(flights, T.TIMESTAMP);
for scheme = ["CHCE","MOST"]
    inDIR = fullfile(out,"map_in_"+scheme) + filesep; outDIR = fullfile(out,"map_out_"+scheme) + filesep;
    inDIR = char(inDIR); outDIR = char(outDIR);
    if exist(inDIR,'dir'), rmdir(inDIR,'s'); end; if exist(outDIR,'dir'), rmdir(outDIR,'s'); end
    mkdir(inDIR); mkdir(fullfile(inDIR,'Shadows')); mkdir(outDIR);
    writematrix([0 0; 0 0], [inDIR 'Slope.csv']); writematrix([0 0; 0 0], [inDIR 'Aspect_cwfromS.csv']);
    writematrix(0.15*ones(2,2), [inDIR 'Albedo.csv']); writematrix(ones(2,2), fullfile(inDIR,'Shadows','Shadow_20220701_120000.csv'));
    obs = NaN(2, numel(fi));
    for c = 1:2
        Tm = tima_full_model(k_true(c),M.vars_init(2),M.vars_init(3),M.vars_init(4),theta_k,M.vars_init(6),M.density,M.dt,M.T_std,T.air_Temp_C,...
            T.r_short_upper,T.r_short_lower,T.r_long_upper,T.windspeed_horiz_ms,M.T_deep,M.T_start,M.layer_size,T.VWC_column,T.evap_depth,...
            T.humidity,M.emissivity,T.pressure_air_Pa,T.temps_to_fit_interp,M.ndays,'albedo',0.15,'slope_angle',0,'aspect_cwfromS',0,...
            'solar_azimuth_cwfromS',T.solarazimuth_cwfromS,'solar_zenith_apparent',T.solarzenith_apparent,'f_diff',T.DF,...
            'shadow_data',single(1),'shadow_time_ind',ones(size(T.air_Temp_C)),'material',M.material,'mantle_thickness',M.mantle_thickness,...
            'k_dry_std_mantle',M.k_dry_std_mantle,'flux_model',char(scheme),'ref_height',3,'roughness',0.003);
        obs(c,:) = Tm(fi);
    end
    for t = 1:numel(fi), writematrix([obs(:,t)'; obs(:,t)'], [inDIR sprintf('TempC_%u.csv',t)]); end
    tic;
    tima_TI_Earth_Mapping(T,M,inDIR,outDIR,1,'FluxModel',char(scheme));
    kmap = readmatrix([outDIR 'TK_Line_1.txt']); fv = readmatrix([outDIR 'fval_Line_1.txt']);
    fprintf('%s mapping (%.0f s): true k %s, mapped k %s, chi2v %s\n', scheme, toc, mat2str(k_true), mat2str(kmap,3), mat2str(fv,3));
end
