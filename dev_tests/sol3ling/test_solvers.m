% Solver-level checks of the edited sol3ling branch on WH2022Inputs.mat
here = fileparts(mfilename('fullpath'));          % dev_tests/sol3ling
root = fileparts(fileparts(here));                % repository root
out  = fullfile(tempdir,'tima_sol3ling_tests');   % test outputs stay outside the repo
if ~exist(out,'dir'), mkdir(out); end
% Reference copies of main's formod/ (as is, and with the branch's 0.5 m/s wind floor)
if ~exist(fullfile(out,'main_formod','tima_heat_transfer.m'),'file')
    mkdir(fullfile(out,'main_formod')); mkdir(fullfile(out,'main_formod_w05'));
    [~,list] = system(sprintf('git -C "%s" ls-tree --name-only main formod/',root));
    for f = splitlines(strtrim(list))'
        [~,~,ext] = fileparts(f{1}); if ~strcmp(ext,'.m'), continue; end
        [~,txt] = system(sprintf('git -C "%s" show main:%s',root,f{1}));
        [~,nm] = fileparts(f{1});
        for d = {'main_formod','main_formod_w05'}
            t = txt; if strcmp(d{1},'main_formod_w05'), t = strrep(strrep(t,'if windspeed_horiz < 1','if windspeed_horiz < 0.5'),'windspeed_horiz = 1; %m/s','windspeed_horiz = 0.5; %m/s'); end
            fid = fopen(fullfile(out,d{1},[nm '.m']),'w'); fprintf(fid,'%s',t); fclose(fid);
        end
    end
end
S = load(fullfile(root,'Example Data','WH2022Inputs.mat'));
T = S.TData; M = S.MData; v = M.vars_init(:)'; mat = char(M.material);
fprintf('vars_init = %s\n', mat2str(v,4));
fprintf('evap_depth: %s, unique %s\n', mat2str(size(T.evap_depth)), mat2str(unique(T.evap_depth)',3));
L = M.layer_size(:)'; fprintf('layer bottoms (cm): %s\n', mat2str(100*cumsum(L),3));

use = @(d) setpath(d, root, out);
args = @(p) {p(1),p(2),p(3),p(4),p(5),p(6), M.density, M.dt, M.T_std, T.air_Temp_C, T.r_short_upper, T.r_short_lower, T.r_long_upper, ...
    T.windspeed_horiz_ms, M.T_deep, M.T_start(:)', L, T.VWC_column, T.evap_depth, T.humidity, M.emissivity, T.pressure_air_Pa};
nv = {'albedo', T.timed_albedo, 'solar_azimuth_cwfromS', T.solarazimuth_cwfromS, ...
    'solar_zenith_apparent', T.solarzenith_apparent, 'f_diff', T.DF, 'material', mat, ...
    'mantle_thickness', M.mantle_thickness, 'k_dry_std_mantle', M.k_dry_std_mantle};

%% A. Default (CHCE) vs main
use(fullfile(out,'main_formod'));     a = args(v); [Tm,~,qlm,~,qcm] = tima_heat_transfer(a{:}, nv{:});
use(fullfile(out,'main_formod_w05')); [Tm05,~,qlm05,~,qcm05] = tima_heat_transfer(a{:}, nv{:});
use(fullfile(root,'formod'));
tic; [Tn,~,qln,keffn,qcn] = tima_heat_transfer(a{:}, nv{:}); tn = toc;
fprintf('\nA. CHCE default (%.1f s): max|new-main| = %.3g C; max|new-main(wind floor 0.5)| = %.3g C\n', tn, max(abs(Tn-Tm)), max(abs(Tn-Tm05)));
fprintf('   latent (all layers) max|new-main05| = %.3g W/m2, sensible = %.3g W/m2, size q_latent new %s main %s\n', ...
    max(abs(qln(:)-qlm05(:))), max(abs(qcn-qcm05)), mat2str(size(qln)), mat2str(size(qlm05)));
% scalar evap depth == constant vector
a2 = a; a2{19} = 0.03; [Ts1] = tima_heat_transfer(a2{:}, nv{:}); a2{19} = 0.03*ones(size(T.air_Temp_C)); [Ts2] = tima_heat_transfer(a2{:}, nv{:});
fprintf('   scalar vs vector evap_depth: max diff %.3g C\n', max(abs(Ts1-Ts2)));
writematrix([Tm Tm05 Tn], fullfile(out,'A_chce_vs_main.csv'));

%% B. MOST: iterations, stability response, z0 sensitivity
pM = v; pM(3:4) = NaN;
res = struct();
for it = [1 2 3 4 5 8 20]
    tic; Tmo = tima_heat_transfer(a{1:2}, NaN, NaN, a{5:end}, nv{:}, 'flux_model','MOST','roughness',0.003,'mo_iterations',it); el = toc;
    res.(sprintf('it%d',it)) = Tmo; fprintf('B. MOST iterations=%2d  %.1f s  range %.2f..%.2f C\n', it, el, min(Tmo), max(Tmo));
end
for it = [1 2 3 4 5 8]
    fprintf('   max|T(it=%d) - T(it=20)| = %.4f C\n', it, max(abs(res.(sprintf('it%d',it)) - res.it20)));
end
% Direct flux checks at representative day / night states
o = struct('ref_height',3,'roughness',0.003,'z0_over_z0h',10,'displacement',0,'mo_iterations',4);
CHn = 0.4^2/(log(3/0.003)*log(3/0.0003));
cases = [320 300 3; 330 300 1.5; 280 290 2; 275 290 1; 301 300 3];
for i = 1:size(cases,1)
    [qs,ql,~,dg] = tima_sensible_and_latent_heat_model(0.1, cases(i,3), cases(i,2), cases(i,1), 85000, 0.3, 0.02, o);
    fprintf('   Ts=%d Ta=%d U=%.1f: q_sens=%7.1f W/m2, zeta=%7.3f, C_H/C_H,neutral=%.2f\n', cases(i,1), cases(i,2), cases(i,3), qs, dg.zeta, dg.C_H/CHn);
end
for it = [1 2 3 4 5 20]
    o.mo_iterations = it; [qs,~,~,dg] = tima_sensible_and_latent_heat_model(0.1, 1.5, 300, 330, 85000, 0.3, 0.02, o);
    o2 = o; [qs2,~,~,dg2] = tima_sensible_and_latent_heat_model(0.1, 1, 290, 275, 85000, 0.3, 0.02, o2);
    fprintf('   iterations %2d: unstable case q_sens %.2f (zeta %.3f); stable case q_sens %.2f (zeta %.3f)\n', it, qs, dg.zeta, qs2, dg2.zeta);
end
% name-value form gives the same answer as the struct form
[qa,qb] = tima_sensible_and_latent_heat_model(0.1,2,295,305,85000,0.4,0.05,'ref_height',3,'roughness',0.003);
o.mo_iterations = 5; [qa2,qb2] = tima_sensible_and_latent_heat_model(0.1,2,295,305,85000,0.4,0.05,o);
fprintf('   name-value vs struct: %.3g %.3g\n', qa-qa2, qb-qb2);
[Tmo,~,qlmo,~,qcmo] = tima_heat_transfer(a{1:2}, NaN, NaN, a{5:end}, nv{:}, 'flux_model','MOST','roughness',0.003);
writematrix([Tmo qcmo qlmo(:,1) qcn qln(:,1)], fullfile(out,'B_most.csv'));
fprintf('   subsurface latent columns all zero under MOST: %d\n', all(all(qlmo(:,2:end)==0)));
try
    tima_heat_transfer(a{1:2}, NaN, NaN, a{5:end}, nv{:}, 'flux_model','MOST','roughness',0.5);
catch err, fprintf('   z0 = 0.5 m guard: %s\n', err.message); end

%% C. Conductivity model selection
for km = ["lu2007","CK2005","LD2015"]
    pk = v; if km=="CK2005", pk(2) = 3.55; end
    ak = args(pk); Tk = tima_heat_transfer(ak{:}, nv{:}, 'conductivity_model', km);
    fprintf('C. conductivity_model %-6s (m=%.2f): range %.2f..%.2f C, max|diff from lu2007| %.3f C\n', km, pk(2), min(Tk), max(Tk), max(abs(Tk-Tn)));
end

%% D. Skin solver, both schemes (first 2 days)
n = 2*1440; idx = 1:n;
ask = {v(1),v(2),v(3),v(4),v(5),v(6), M.density, M.dt, M.T_std, T.air_Temp_C(idx), T.r_short_upper(idx), T.r_short_lower(idx), T.r_long_upper(idx), ...
    T.windspeed_horiz_ms(idx), M.T_deep, [T.temps_to_fit_interp(1)+273.15 M.T_start(:)'], L, T.VWC_column(idx,:), T.evap_depth(idx), T.humidity(idx), M.emissivity, T.pressure_air_Pa(idx)};
nvs = {'albedo', T.timed_albedo(idx), 'solar_azimuth_cwfromS', T.solarazimuth_cwfromS(idx), ...
    'solar_zenith_apparent', T.solarzenith_apparent(idx), 'f_diff', T.DF(idx), 'material', mat};
tic; [Tsk1,~,qlsk1,~,qcsk1] = tima_heat_transfer_skin(ask{:}, nvs{:}); t1 = toc;
ask2 = ask; ask2{3} = NaN; ask2{4} = NaN;
tic; [Tsk2,~,qlsk2,~,qcsk2] = tima_heat_transfer_skin(ask2{:}, nvs{:}, 'flux_model','MOST','roughness',0.003); t2 = toc;
use(fullfile(out,'main_formod_w05'));
tic; Tsk0 = tima_heat_transfer_skin(ask{:}, nvs{:}); t0 = toc;
use(fullfile(root,'formod'));
fprintf('D. skin CHCE %.1f s range %.2f..%.2f, max|new-main(w0.5)| %.3g C; skin MOST %.1f s range %.2f..%.2f; obs range %.2f..%.2f\n', ...
    t1, min(Tsk1), max(Tsk1), max(abs(Tsk1-Tsk0)), t2, min(Tsk2), max(Tsk2), min(T.temps_to_fit_interp(idx)), max(T.temps_to_fit_interp(idx)));
fprintf('   skin q_latent size %s\n', mat2str(size(qlsk1)));

%% E. full model with Initialize (material now passed through)
tic; Tf = tima_full_model(a{1:15}, M.T_start(:)', a{17:22}, T.temps_to_fit_interp, 2, nv{:}, 'Initialize', true);
fprintf('E. full_model Initialize=true: %.1f s, range %.2f..%.2f C\n', toc, min(Tf), max(Tf));

function setpath(d, root, out)
    warning('off','MATLAB:rmpath:DirNotFound');
    rmpath(fullfile(root,'formod')); rmpath(fullfile(out,'main_formod')); rmpath(fullfile(out,'main_formod_w05'));
    addpath(root, fullfile(root,'ext'), fullfile(root,'mcmc'));
    addpath(d,'-begin');
end
