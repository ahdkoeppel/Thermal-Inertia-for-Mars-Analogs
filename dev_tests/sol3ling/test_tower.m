% End-to-end checks of tima_TI_Earth_Tower on WH2022Inputs.mat after the sol3ling edits
here = fileparts(mfilename('fullpath'));          % dev_tests/sol3ling
root = fileparts(fileparts(here));                % repository root
out  = fullfile(tempdir,'tima_sol3ling_tests');   % test outputs stay outside the repo
if ~exist(out,'dir'), mkdir(out); end
addpath(root, fullfile(root,'formod'), fullfile(root,'ext'), fullfile(root,'mcmc'));
set(0,'DefaultFigureVisible','off');
S = load(fullfile(root,'Example Data','WH2022Inputs.mat'));
T = S.TData; M0 = S.MData;
M0.slope_angle = 0; M0.aspect_cwfromS = 0;   % WH2022Inputs predates these fields
M0.minit = M0.minit(:,1:16); M0.nwalkers = 16; M0.nstep = 4; M0.ThinChain = 1; M0.burnin_mcmc = 0;
M0.notes = 'edit test';
fprintf('initial walkers within default bounds? thetaE min %.3f, CH range %.0f-%.0f, CE range %.0f-%.0f\n', ...
    min(M0.minit(6,:)), min(M0.minit(3,:)), max(M0.minit(3,:)), min(M0.minit(4,:)), max(M0.minit(4,:)));

%% 1. tima_model_args + tima_full_model reproduce a direct solver call
P = [M0.vars_init(:)' log10(0.01)];
[pos,nv] = tima_model_args(P,T,M0,'1layer',{'flux_model','CHCE'});
Ta = tima_full_model(pos{:},T.temps_to_fit_interp,M0.ndays,nv{:});
Tb = tima_heat_transfer(P(1),P(2),P(3),P(4),P(5),P(6),M0.density,M0.dt,M0.T_std,T.air_Temp_C,T.r_short_upper,T.r_short_lower,T.r_long_upper,...
    T.windspeed_horiz_ms,M0.T_deep,M0.T_start,M0.layer_size,T.VWC_column,T.evap_depth,T.humidity,M0.emissivity,T.pressure_air_Pa,...
    'albedo',T.timed_albedo,'slope_angle',0,'aspect_cwfromS',0,'solar_azimuth_cwfromS',T.solarazimuth_cwfromS,...
    'solar_zenith_apparent',T.solarzenith_apparent,'f_diff',T.DF,'material',M0.material,'mantle_thickness',M0.mantle_thickness,'k_dry_std_mantle',M0.k_dry_std_mantle);
fprintf('1. model_args path vs direct call: max diff %.3g C\n', max(abs(Ta-Tb)));

%% 2. Tower runs
runs = {
  'a_default_CHCE_porosity_MCMC', {'MCMC',true}
  'b_MOST_fitz0_MCMC',            {'MCMC',true,'FluxModel','MOST','FitZ0',true}
  'c_CHCE_fitthetak_2layer_MCMC', {'MCMC',true,'ThetaK','fit','Mode','2layer'}
  'd_MOST_CK2005_fixedlower_MCMC',{'MCMC',true,'FluxModel','MOST','ConductivityModel','CK2005','Mode','2layer_fixed_lower'}
  'e_CHCE_fixeddepth_surrogate',  {'MCMC',false,'Mode','2layer_fixed_depth'}
};
% Choose runs before calling, e.g. matlab -batch "run_select=2:3; do_extras=false; run('test_tower.m')"
if ~exist('run_select','var'), run_select = 1:size(runs,1); end
if ~exist('do_extras','var'), do_extras = true; end
for r = run_select
    od = fullfile(out,runs{r,1}); if ~exist(od,'dir'), mkdir(od); end
    delete(fullfile(od,'*'));
    M = M0;
    if contains(runs{r,1},'MOST'), M.ref_height = 3; M.roughness = 0.003; M.z0_over_z0h = 10; M.displacement = 0; end
    tic;
    try
        [models,names,RESULTS] = tima_TI_Earth_Tower(T,M,[od filesep],runs{r,2}{:},'SaveResults',true);
        fprintf('\n2%s: %.0f s, %d params: %s\n', runs{r,1}, toc, numel(names), strjoin(names,' | '));
        fprintf('   RESULTS (median/best): %s\n', mat2str(RESULTS(min(2,size(RESULTS,1)),:),4));
        L = dir(fullfile(od,'*.txt')); fprintf('%s', fileread(fullfile(od,L(1).name)));
    catch err
        fprintf('\n2%s: ERROR %s\n   at %s line %d\n', runs{r,1}, err.message, err.stack(1).name, err.stack(1).line);
    end
    close all
end

if ~do_extras, return, end
%% 3. Guards
M = M0; M.ref_height = 3; M.roughness = 0.5;
try, tima_TI_Earth_Tower(T,M,[out filesep],'FluxModel','MOST'); catch err, fprintf('\n3. z0 guard: %s\n', err.message); end
try, tima_TI_Earth_Tower(T,M0,[out filesep],'m_max',2); catch err, fprintf('3. lu2007 m guard: %s\n', err.message); end
M = M0; M.density = 3200;
try, tima_TI_Earth_Tower(T,M,[out filesep]); catch err, fprintf('3. porosity guard: %s\n', err.message); end

%% 4. Legacy plot call (MData without the parameter registry; RESULTS in the original 6-parameter order)
try
    tima_plot_results(T,M0,M0.vars_init(1:6)',{'k','m','CH','CE','tk','tE'},'Mode','1layer'); close all
    fprintf('4. legacy tima_plot_results call: ran OK\n');
catch err, fprintf('4. legacy plot: ERROR %s\n', err.message); end

%% 5. Prep-script label lookup on a synthetic Additional_Inputs file
f = fullfile(out,'Additional_Inputs_test.txt');
fid = fopen(f,'w'); fprintf(fid,'Density (kg/m3): 1487\nEmissivity: 0.966\nMaterial: basalt\nref_height: 2.5\nroughness: 0.003\n'); fclose(fid);
fileID = fopen(f,'r'); var=1; clear Addldata Addlkeys site
while ~feof(fileID)
    line = fgetl(fileID);
    if ischar(line)
        parts = strsplit(line, ':');
        if length(parts) == 2
            varValue = strtrim(parts{2}); numericValue = str2double(varValue);
            if ~isnan(numericValue), Addldata{var} = numericValue; Addlkeys{var} = strtrim(parts{1}); var = var+1;
            else, Addldata{var} = varValue; Addlkeys{var} = strtrim(parts{1}); var = var+1; end
        end
    end
end
fclose(fileID);
site_keys = {'ref_height','roughness','z0_over_z0h','displacement','particle_density'};
site_defaults = {3, 0.01, 10, 0, NaN};
for i = 1:numel(site_keys)
    j = find(strcmpi(Addlkeys,site_keys{i}),1);
    if isempty(j), site.(site_keys{i}) = site_defaults{i}; else, site.(site_keys{i}) = Addldata{j}; end
end
fprintf('5. prep lookup: %s; positional Addldata{1..3} = %g, %g, %s\n', jsonencode(site), Addldata{1}, Addldata{2}, Addldata{3});
