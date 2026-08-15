%% =========================================================================
% unit_RF_with_area_label
%
% Purpose
% -------
% Replace Step 1 of RF_analysis.m:
% 1. Load bined_data_allruns.mat from every kilosort* folder.
% 2. Find the RF run by rf_stim_tag.
% 3. Compute every unit's RF with the unchanged RF_analysis.m Step 1 method.
% 4. Load final depth-region boundaries from the probe-level
%    site_rf_results.mat produced by Recording_site_RF.m.
% 5. Assign one area ID and one area name to every unit from unit_depth_um.
% 6. Save all RF results and area labels together in all_unit_rf_results.mat.
% 7. Save the all-unit depth-sorted RF mosaic as
%    all_unit_rf_map_depth_desc.png.
%
% RF calculation retained from RF_analysis.m Step 1
% -------------------------------------------------
% - raw_count is unit x trial x bin, or unit x trial for one bin.
% - response_count_trial = sum(raw_count, 3), or raw_count itself for one bin.
% - Counts are not divided by trial duration.
% - RF map and 2-D Gaussian fitting are unchanged.
% - Plot order is larger depth first; equal depth keeps original unit order.
%
% Area assignment
% ---------------
% - Uses site_rf.area_segmentation.boundaries_um and region_names.
% - Regions are ordered from small depth (probe tip) to large depth.
% - A unit exactly on a boundary belongs to the larger-depth region.
% - "NA" is treated as an ordinary area name.
% - Any NaN/Inf unit_depth_um is a fatal error.
% - Every finite depth is assigned by the same boundary comparison used for
%   recording sites; depths below/above all boundaries enter the first/last
%   region, respectively.
%
% Required input
% --------------
% Probe folder:
%   site_rf_results.mat
%
% Every kilosort* folder:
%   bined_data_allruns.mat
%
% Output in every kilosort* folder
% --------------------------------
%   all_unit_rf_results.mat        variable: unit_rf
%   all_unit_rf_map_depth_desc.png
%
% Important output fields
% -----------------------
% unit_rf.rf_stim_tag
% unit_rf.probe_idx
% unit_rf.unit_ids
% unit_rf.unit_depth_um
% unit_rf.unit_channel
% unit_rf.response_count_trial
% unit_rf.xPos_trial
% unit_rf.yPos_trial
% unit_rf.stimsize_trial
% unit_rf.rfs.map / x / y
% unit_rf.rfstimsize
% unit_rf.fit.center / size / rsquare / params
% unit_rf.plot.depth_desc_order
% unit_rf.area_id
% unit_rf.area_name
% unit_rf.area_segmentation
% unit_rf.area_boundaries_um
% unit_rf.area_region_names
% unit_rf.area_region_depth_ranges_um
% unit_rf.area_boundary_is_program_defined
% unit_rf.area_site_assignment_rule
% unit_rf.area_n_units_by_region
% =========================================================================

clc;
clear;


%% ----------------------- User parameters -----------------------

root_folder = 'I:\np_data';
runName = 'RafiL001p0120';
runind = 1;              % run index after -g
probes = [0,1];          % probe indices after -prb

% RF run used for computing every unit's RF.
rf_stim_tag = '[RFG_coarse2dg_99_4_150isi]';

% Existing output is overwritten when true.
force_overwrite_output = true;

% Input and output names.
site_rf_mat_name = 'site_rf_results.mat';
bined_mat_name = 'bined_data_allruns.mat';
all_unit_rf_mat_name = 'all_unit_rf_results.mat';
all_unit_rf_png_name = 'all_unit_rf_map_depth_desc.png';


%% ----------------------- Build shared session paths -----------------------

run_g = sprintf('%s_g%d', runName, runind);
destDir = fullfile(root_folder, run_g);
cat_folder = fullfile(destDir, ['catgt_' run_g]);

fprintf('destDir     : %s\n', destDir);
fprintf('cat_folder  : %s\n', cat_folder);
fprintf('RF stim tag : %s\n', rf_stim_tag);


%% ----------------------- Process each probe folder -----------------------

for ip = 1:numel(probes)
    thisProbe = probes(ip);
    imecStr = sprintf('imec%d', thisProbe);
    probe_folder = fullfile(cat_folder, [run_g '_' imecStr]);

    fprintf('\n============================================================\n');
    fprintf('Processing probe %d\n', thisProbe);
    fprintf('probe_folder: %s\n', probe_folder);
    fprintf('============================================================\n');

    if ~isfolder(probe_folder)
        warning('probe_folder does not exist, skipping probe %d: %s', ...
            thisProbe, probe_folder);
        continue;
    end

    %% ---- Load final site-derived area segmentation once per probe ----

    site_rf_file = fullfile(probe_folder, site_rf_mat_name);
    area_segmentation = load_site_area_segmentation( ...
        site_rf_file, thisProbe);

    fprintf('Loaded %d final depth region(s) from:\n  %s\n', ...
        area_segmentation.n_regions, site_rf_file);
    fprintf('Boundaries (um): %s\n', ...
        mat2str(area_segmentation.boundaries_um, 10));
    fprintf('Region names, small to large depth: %s\n', ...
        strjoin(area_segmentation.region_names(:)', ', '));

    %% ---- Find kilosort folders ----

    d = dir(fullfile(probe_folder, 'kilosort*'));
    d = d([d.isdir]);
    if isempty(d)
        warning('No kilosort* folders found under probe %d: %s', ...
            thisProbe, probe_folder);
        continue;
    end

    [~, idx] = sort(lower({d.name}));
    d = d(idx);

    fprintf('Found %d kilosort folder(s) under probe %d.\n', ...
        numel(d), thisProbe);

    %% ---- Compute and label all units in every kilosort folder ----

    for i = 1:numel(d)
        ksDir = fullfile(d(i).folder, d(i).name);
        bined_file = fullfile(ksDir, bined_mat_name);
        mat_file = fullfile(ksDir, all_unit_rf_mat_name);
        png_file = fullfile(ksDir, all_unit_rf_png_name);

        fprintf('\nProcessing probe %d, ksDir:\n  %s\n', ...
            thisProbe, ksDir);

        if isfile(mat_file) && ~force_overwrite_output
            fprintf(['Output exists and overwrite is disabled; ' ...
                'skipping this kilosort folder:\n  %s\n'], mat_file);
            continue;
        end

        if ~isfile(bined_file)
            error('Missing file: %s', bined_file);
        end

        S = load(bined_file, 'bined_data_allruns');
        if ~isfield(S, 'bined_data_allruns')
            error('bined_data_allruns not found in %s', bined_file);
        end
        bined_data_allruns = S.bined_data_allruns;

        rf_idx = find_bined_run_by_stim_tag( ...
            bined_data_allruns, rf_stim_tag);
        if isempty(rf_idx)
            error('RF stim_tag not found in bined_data_allruns: %s', ...
                rf_stim_tag);
        end
        if numel(rf_idx) > 1
            error('Duplicate RF stim_tag found in bined_data_allruns: %s', ...
                rf_stim_tag);
        end

        rf_data = bined_data_allruns{rf_idx};

        %% ---- RF calculation: unchanged RF_analysis.m Step 1 ----

        unit_rf = compute_unit_rf_from_bined_run( ...
            rf_data, rf_stim_tag);

        %% ---- Strict unit identity/depth checks and area assignment ----

        validate_unit_ids_and_depths(unit_rf, thisProbe, ksDir);

        [area_id, area_name] = assign_units_to_regions( ...
            unit_rf.unit_depth_um, ...
            area_segmentation.boundaries_um, ...
            area_segmentation.region_names);

        %% ---- Add labels and provenance to the Step 1 result ----

        unit_rf.probe_idx = thisProbe;
        unit_rf.area_id = area_id;
        unit_rf.area_name = area_name;

        % Keep the complete final site-derived segmentation for provenance.
        unit_rf.area_segmentation = area_segmentation;

        % Duplicate the most-used fields at top level for simple downstream
        % filtering in model_data_prepar scripts.
        unit_rf.area_boundaries_um = ...
            area_segmentation.boundaries_um;
        unit_rf.area_region_names = ...
            area_segmentation.region_names;
        unit_rf.area_region_depth_ranges_um = ...
            area_segmentation.region_depth_ranges_um;
        unit_rf.area_boundary_is_program_defined = ...
            area_segmentation.boundary_is_program_defined;
        unit_rf.area_site_assignment_rule = ...
            area_segmentation.site_assignment_rule;
        unit_rf.area_n_units_by_region = accumarray( ...
            area_id, 1, [area_segmentation.n_regions, 1], @sum, 0);

        unit_rf.source = struct();
        unit_rf.source.bined_data_file = bined_file;
        unit_rf.source.bined_rf_run_index = rf_idx;
        unit_rf.source.site_rf_results_file = site_rf_file;
        unit_rf.plot.all_unit_rf_map_depth_desc_png = png_file;

        %% ---- Save all units ----

        save(mat_file, 'unit_rf');
        plot_rf_map_depth_desc(unit_rf, png_file);

        fprintf('Saved all-unit RF result and area labels:\n');
        fprintf('  %s\n', mat_file);
        fprintf('Saved all-unit depth-sorted RF map:\n');
        fprintf('  %s\n', png_file);

        fprintf('Unit counts by region:\n');
        for k = 1:area_segmentation.n_regions
            fprintf('  %d  %-20s  %d units\n', ...
                k, area_segmentation.region_names{k}, ...
                unit_rf.area_n_units_by_region(k));
        end
    end
end

fprintf('\nDone.\n');


%% ======================= Local functions =======================

function rf_idx = find_bined_run_by_stim_tag(bined_data_allruns, rf_stim_tag)
%% =========================================================================
% Find the entry in bined_data_allruns whose .stim_tag matches rf_stim_tag.
% =========================================================================

rf_idx = [];

if ~iscell(bined_data_allruns)
    error('bined_data_allruns must be a cell array.');
end

for r = 1:numel(bined_data_allruns)
    if isempty(bined_data_allruns{r})
        continue;
    end
    if ~isstruct(bined_data_allruns{r})
        continue;
    end
    if ~isfield(bined_data_allruns{r}, 'stim_tag')
        continue;
    end

    if strcmp(bined_data_allruns{r}.stim_tag, rf_stim_tag)
        rf_idx(end+1) = r; %#ok<AGROW>
    end
end
end

function unit_rf = compute_unit_rf_from_bined_run(rf_data, rf_stim_tag)
%% =========================================================================
% Compute unit RF maps and Gaussian fits from one RF run in bined_data_allruns.
%
% Supports:
% raw_count = unit x trial x bin
% raw_count = unit x trial when there is only one bin
% =========================================================================

validate_rf_bined_data(rf_data);

unit_ids = rf_data.unit_ids(:);
raw_count = double(rf_data.raw_count);
nUnit = size(raw_count, 1);
nTrial = size(raw_count, 2);

if numel(unit_ids) ~= nUnit
    error('numel(unit_ids) does not match size(raw_count,1).');
end

if ismatrix(raw_count)
    response_count_trial = raw_count;
else
    response_count_trial = sum(raw_count, 3);
    response_count_trial = reshape(response_count_trial, [nUnit, nTrial]);
end

unit_depth_um = get_optional_unit_vector(rf_data, 'unit_depth_um', nUnit);
unit_channel = get_optional_unit_vector(rf_data, 'unit_channel', nUnit);

[xPos_trial, yPos_trial, stimsize_trial] = ...
    get_trial_position_from_conditions(rf_data.conditions, ...
    rf_data.condition_index_per_trial, ...
    nTrial);

rfstimsize = get_single_stimsize(stimsize_trial);

[RFmap, unique_x, unique_y] = compute_rf_map( ...
    response_count_trial, xPos_trial, yPos_trial);

fit_results = fitGaussianHeatmaps(RFmap, unique_x, unique_y, rfstimsize);

unit_rf = struct();
unit_rf.rf_stim_tag = rf_stim_tag;
unit_rf.unit_ids = unit_ids;
unit_rf.unit_depth_um = unit_depth_um;
unit_rf.unit_channel = unit_channel;
unit_rf.response_count_trial = response_count_trial;
unit_rf.xPos_trial = xPos_trial;
unit_rf.yPos_trial = yPos_trial;
unit_rf.stimsize_trial = stimsize_trial;
unit_rf.rfs = struct();
unit_rf.rfs.map = RFmap;
unit_rf.rfs.x = unique_x;
unit_rf.rfs.y = unique_y;
unit_rf.rfstimsize = rfstimsize;
unit_rf.fit = fit_results;
unit_rf.plot.depth_desc_order = get_depth_desc_order(unit_depth_um, nUnit);
end

function validate_rf_bined_data(rf_data)
%% =========================================================================
% Validate required fields for RF analysis.
% =========================================================================

required_fields = { ...
    'stim_tag', ...
    'unit_ids', ...
    'raw_count', ...
    'condition_index_per_trial', ...
    'conditions'};

for k = 1:numel(required_fields)
    f = required_fields{k};
    if ~isfield(rf_data, f)
        error('Required field missing from RF bined data: %s', f);
    end
end

if ~(ismatrix(rf_data.raw_count) || ndims(rf_data.raw_count) == 3)
    error('rf_data.raw_count must be unit x trial or unit x trial x bin.');
end

if ~isnumeric(rf_data.condition_index_per_trial)
    error('rf_data.condition_index_per_trial must be numeric.');
end

if ~isstruct(rf_data.conditions)
    error('rf_data.conditions must be a struct array.');
end
end

function v = get_optional_unit_vector(rf_data, field_name, nUnit)
%% =========================================================================
% Read an optional unit-level vector from rf_data.
% If the field is missing, return NaN.
% =========================================================================

if isfield(rf_data, field_name)
    v = rf_data.(field_name);
    v = double(v(:));

    if numel(v) ~= nUnit
        warning('%s exists but its length does not match nUnit. Filling with NaN.', field_name);
        v = nan(nUnit, 1);
    end
else
    v = nan(nUnit, 1);
end
end

function [xPos_trial, yPos_trial, stimsize_trial] = get_trial_position_from_conditions(conditions, condition_index_per_trial, nTrial)
%% =========================================================================
% Reconstruct trial-wise xPos, yPos, and stimsize from condition definitions.
% =========================================================================

condition_index_per_trial = condition_index_per_trial(:);
if numel(condition_index_per_trial) ~= nTrial
    error('condition_index_per_trial length does not match number of trials.');
end

x_field = find_field_case_insensitive(conditions, ...
    {'xPos', 'xpos', 'x_pos', 'x', 'centerX', 'center_x'});
y_field = find_field_case_insensitive(conditions, ...
    {'yPos', 'ypos', 'y_pos', 'y', 'centerY', 'center_y'});
size_field = find_field_case_insensitive(conditions, ...
    {'stimsize', 'stim_size', 'stimSize', 'size'});

if isempty(x_field)
    error('No x position field found in rf_data.conditions.');
end
if isempty(y_field)
    error('No y position field found in rf_data.conditions.');
end
if isempty(size_field)
    error('No stimulus size field found in rf_data.conditions.');
end

xPos_trial = nan(nTrial, 1);
yPos_trial = nan(nTrial, 1);
stimsize_trial = nan(nTrial, 1);

nCond = numel(conditions);

for t = 1:nTrial
    c = condition_index_per_trial(t);

    if ~isfinite(c) || c ~= round(c) || c < 1 || c > nCond
        error('Invalid condition index at trial %d: %g', t, c);
    end

    xPos_trial(t) = get_numeric_scalar_from_struct(conditions(c), x_field);
    yPos_trial(t) = get_numeric_scalar_from_struct(conditions(c), y_field);
    stimsize_trial(t) = get_numeric_scalar_from_struct(conditions(c), size_field);
end
end

function field_name = find_field_case_insensitive(S, candidates)
%% =========================================================================
% Case-insensitive field-name lookup.
% =========================================================================

field_name = '';

if isempty(S) || ~isstruct(S)
    return;
end

fn = fieldnames(S);
fn_lower = lower(fn);

for k = 1:numel(candidates)
    cand = lower(candidates{k});
    idx = find(strcmp(fn_lower, cand), 1);
    if ~isempty(idx)
        field_name = fn{idx};
        return;
    end
end
end

function x = get_numeric_scalar_from_struct(S, field_name)
%% =========================================================================
% Extract one numeric scalar from a struct field.
% =========================================================================

val = S.(field_name);

if isnumeric(val) || islogical(val)
    if isempty(val) || numel(val) ~= 1
        error('Field %s is not a scalar.', field_name);
    end
    x = double(val);
    return;
end

if isstring(val)
    if isempty(val) || numel(val) ~= 1
        error('Field %s is not a scalar string.', field_name);
    end
    x = str2double(val);
    return;
end

if ischar(val)
    x = str2double(val);
    return;
end

error('Field %s has unsupported type.', field_name);
end

function rfstimsize = get_single_stimsize(stimsize_trial)
%% =========================================================================
% Require one unique finite stimulus size for the RF run.
% =========================================================================

finite_sizes = stimsize_trial(isfinite(stimsize_trial));

if isempty(finite_sizes)
    error('No finite stimsize values found for RF run.');
end

unique_sizes = unique(finite_sizes);

if numel(unique_sizes) ~= 1
    error(['RF run has multiple stimulus sizes. Current first-step fit ' ...
        'expects one scalar stimsize. Found %d unique sizes.'], ...
        numel(unique_sizes));
end

rfstimsize = unique_sizes(1);
end

function [RFmap, unique_x, unique_y] = compute_rf_map(response_count_trial, xPos_trial, yPos_trial)
%% =========================================================================
% Compute one-eye RF map:
%
% RFmap(unit, y, x) = mean response_count_trial(unit, trials at x/y)
% =========================================================================

[nUnit, nTrial] = size(response_count_trial);

xPos_trial = xPos_trial(:);
yPos_trial = yPos_trial(:);

if numel(xPos_trial) ~= nTrial || numel(yPos_trial) ~= nTrial
    error('xPos_trial/yPos_trial length does not match number of trials.');
end

good_trial = isfinite(xPos_trial) & isfinite(yPos_trial);
if ~any(good_trial)
    error('No finite x/y positions found.');
end

unique_x = unique(xPos_trial(good_trial));
unique_y = unique(yPos_trial(good_trial));

nXpos = numel(unique_x);
nYpos = numel(unique_y);

RFmap = nan(nUnit, nYpos, nXpos);

for x = 1:nXpos
    take_x = xPos_trial == unique_x(x);
    for y = 1:nYpos
        take_xy = take_x & yPos_trial == unique_y(y);
        if any(take_xy)
            RFmap(:, y, x) = mean(response_count_trial(:, take_xy), 2, 'omitnan');
        end
    end
end
end

function results = fitGaussianHeatmaps(data, xc, yc, stimsize)
%% =========================================================================
% Fit 2D Gaussians to RF heatmaps.
%
% Output:
% results.center  : N x 2 [x0, y0]
% results.size    : N x 2 [r95_x, r95_y]
% results.rsquare : N x 1 R^2
% results.params  : N x 6 [amp, x0, y0, sx, sy, offset]
%
% Notes:
% Apply a heuristic lower bound on corrected RF sigma.
% This lower bound is set to stimsize/4, so the minimum reported
% 95% RF width is approximately one stimulus size.
% =========================================================================

if nargin < 4
    error('fitGaussianHeatmaps requires data, xc, yc, and stimsize.');
end

[N, Y, X] = size(data);

xc = xc(:)';
yc = yc(:)';

if numel(xc) ~= X
    error('numel(xc) does not match size(data,3).');
end
if numel(yc) ~= Y
    error('numel(yc) does not match size(data,2).');
end

[XG, YG] = meshgrid(xc, yc);
xy_all = [XG(:), YG(:)];

results = struct();
results.center = nan(N, 2);
results.size = nan(N, 2);
results.rsquare = nan(N, 1);
results.params = nan(N, 6);

gauss2d = @(p,xy) p(1).*exp(-(((xy(:,1)-p(2)).^2)/(2*p(4)^2) + ...
    ((xy(:,2)-p(3)).^2)/(2*p(5)^2))) + p(6);

eps_sigma = 1e-3;
has_lsqcurvefit = exist('lsqcurvefit', 'file') == 2;

if has_lsqcurvefit
    opts_lsq = optimoptions('lsqcurvefit', ...
        'Display', 'off', ...
        'TolFun', 1e-6);
else
    warning('lsqcurvefit not found. Using fminsearch fallback for Gaussian fitting.');
    opts_fmin = optimset('Display', 'off', ...
        'TolFun', 1e-6, ...
        'MaxIter', 2000, ...
        'MaxFunEvals', 10000);
end

for k = 1:N
    Z = squeeze(data(k, :, :));
    zv_all = Z(:);

    finite_mask = isfinite(zv_all) & isfinite(xy_all(:,1)) & isfinite(xy_all(:,2));
    if ~any(finite_mask)
        continue;
    end

    xy = xy_all(finite_mask, :);
    zv = zv_all(finite_mask);

    total = sum(zv);
    if total <= 0
        continue;
    end

    amp0 = max(zv) - min(zv);
    off0 = min(zv);
    if amp0 <= 0
        amp0 = eps_sigma;
    end

    x0 = sum(xy(:,1) .* zv) / total;
    y0 = sum(xy(:,2) .* zv) / total;
    sx0 = sqrt(sum((xy(:,1) - x0).^2 .* zv) / total);
    sy0 = sqrt(sum((xy(:,2) - y0).^2 .* zv) / total);
    sx0 = max(sx0, eps_sigma);
    sy0 = max(sy0, eps_sigma);

    p0 = [amp0, x0, y0, sx0, sy0, off0];

    lb = [0, min(xc), min(yc), eps_sigma, eps_sigma, -Inf];
    ub = [Inf, max(xc), max(yc), Inf, Inf, Inf];

    if has_lsqcurvefit
        try
            [p, ~, ~, flag] = lsqcurvefit(gauss2d, p0, xy, zv, lb, ub, opts_lsq);
        catch
            p = p0;
            flag = -1;
        end

        if flag <= 0
            warning('Gaussian fit for unit index %d did not converge.', k);
        end
    else
        obj = @(p) gaussian_sse_with_penalty(p, xy, zv, gauss2d, lb, ub);
        try
            [p, ~, flag] = fminsearch(obj, p0, opts_fmin);
        catch
            p = p0;
            flag = -1;
        end
        p = enforce_gaussian_bounds(p, lb, ub, eps_sigma);

        if flag <= 0
            warning('Gaussian fminsearch fit for unit index %d did not converge.', k);
        end
    end

    zfit = gauss2d(p, xy);
    SSres = sum((zv - zfit).^2);
    SStot = sum((zv - mean(zv)).^2);

    if SStot > 0
        r2 = 1 - SSres / SStot;
    else
        r2 = NaN;
    end

    varK = stimsize^2 / 12;
    sxr = sqrt(max(p(4)^2 - varK, 0));
    syr = sqrt(max(p(5)^2 - varK, 0));

    sx = max(sxr, stimsize / 4);
    sy = max(syr, stimsize / 4);

    r95 = 2 * 1.96 * [sx, sy];

    results.center(k, :) = [p(2), p(3)];
    results.size(k, :) = r95;
    results.rsquare(k) = r2;
    results.params(k, :) = p;
end
end

function sse = gaussian_sse_with_penalty(p, xy, zv, gauss2d, lb, ub)
%% =========================================================================
% Objective for fminsearch fallback.
% =========================================================================

penalty = 0;

for j = 1:numel(p)
    if isfinite(lb(j)) && p(j) < lb(j)
        penalty = penalty + 1e12 * (lb(j) - p(j))^2;
    end
    if isfinite(ub(j)) && p(j) > ub(j)
        penalty = penalty + 1e12 * (p(j) - ub(j))^2;
    end
end

if p(4) <= 0 || p(5) <= 0 || p(1) < 0
    penalty = penalty + 1e12;
end

try
    zfit = gauss2d(p, xy);
    residual = zv - zfit;
    sse = sum(residual.^2) + penalty;
catch
    sse = Inf;
end
end

function p = enforce_gaussian_bounds(p, lb, ub, eps_sigma)
%% =========================================================================
% Enforce Gaussian parameter bounds after fminsearch fallback.
% =========================================================================

for j = 1:numel(p)
    if isfinite(lb(j))
        p(j) = max(p(j), lb(j));
    end
    if isfinite(ub(j))
        p(j) = min(p(j), ub(j));
    end
end

p(1) = max(p(1), 0);
p(4) = max(p(4), eps_sigma);
p(5) = max(p(5), eps_sigma);
end

function plot_rf_map_depth_desc(unit_rf, png_file)
%% =========================================================================
% Plot RF maps sorted by descending unit_depth_um.
%
% This version builds one RGB mosaic image directly and saves it with imwrite.
% =========================================================================

RFmap = unit_rf.rfs.map;
unit_depth_um = unit_rf.unit_depth_um(:);
nUnit = numel(unit_rf.unit_ids);

if size(RFmap, 1) ~= nUnit
    error('size(unit_rf.rfs.map,1) does not match numel(unit_rf.unit_ids).');
end

order = get_depth_desc_order(unit_depth_um, nUnit);

tile_scale = 5;
gap_pix = 1;
margin_pix = 6;

nCols = ceil(sqrt(nUnit * 1.25));
nRows = ceil(nUnit / nCols);

[~, nY, nX] = size(RFmap);
tile_h = nY * tile_scale;
tile_w = nX * tile_scale;

img_h = 2 * margin_pix + nRows * tile_h + (nRows - 1) * gap_pix;
img_w = 2 * margin_pix + nCols * tile_w + (nCols - 1) * gap_pix;

mosaic_rgb = ones(img_h, img_w, 3);
cmap = parula(256);

for ii = 1:nUnit
    u = order(ii);
    row = floor((ii - 1) / nCols) + 1;
    col = mod(ii - 1, nCols) + 1;

    y0 = margin_pix + (row - 1) * (tile_h + gap_pix) + 1;
    x0 = margin_pix + (col - 1) * (tile_w + gap_pix) + 1;

    yidx = y0:(y0 + tile_h - 1);
    xidx = x0:(x0 + tile_w - 1);

    Z = squeeze(RFmap(u, :, :));
    Z = flipud(Z);

    tile_rgb = rf_tile_to_rgb(Z, cmap, tile_scale);
    mosaic_rgb(yidx, xidx, :) = tile_rgb;
end

imwrite(mosaic_rgb, png_file);
end

function tile_rgb = rf_tile_to_rgb(Z, cmap, tile_scale)
%% =========================================================================
% Convert one RF map to an RGB tile.
% Each unit is scaled independently, similar to using imagesc separately.
% =========================================================================

finite_mask = isfinite(Z);
tile_h = size(Z, 1) * tile_scale;
tile_w = size(Z, 2) * tile_scale;
tile_rgb = ones(tile_h, tile_w, 3);

if ~any(finite_mask(:))
    return;
end

zmin = min(Z(finite_mask));
zmax = max(Z(finite_mask));

if zmax > zmin
    Zn = (Z - zmin) ./ (zmax - zmin);
else
    if zmax == 0
        Zn = zeros(size(Z));
    else
        Zn = 0.5 * ones(size(Z));
    end
end

Zn(~finite_mask) = NaN;

idx = round(Zn * 255) + 1;
idx(idx < 1) = 1;
idx(idx > 256) = 256;

rgb_small = ones(size(Z,1), size(Z,2), 3);
for yy = 1:size(Z,1)
    for xx = 1:size(Z,2)
        if isfinite(idx(yy,xx))
            rgb_small(yy,xx,:) = reshape(cmap(idx(yy,xx), :), [1 1 3]);
        else
            rgb_small(yy,xx,:) = [1 1 1];
        end
    end
end

tile_rgb = repelem(rgb_small, tile_scale, tile_scale, 1);
end

function order = get_depth_desc_order(unit_depth_um, nUnit)
%% =========================================================================
% Sort by descending depth.
% Same depth uses original unit index order.
% NaN depth is placed last.
% =========================================================================

unit_depth_um = unit_depth_um(:);
if numel(unit_depth_um) ~= nUnit
    unit_depth_um = nan(nUnit, 1);
end

unit_index = (1:nUnit)';
finite_depth = isfinite(unit_depth_um);

finite_idx = unit_index(finite_depth);
finite_depth_val = unit_depth_um(finite_depth);

if isempty(finite_idx)
    order = unit_index;
    return;
end

sort_table = [-finite_depth_val, finite_idx];
[~, sort_pos] = sortrows(sort_table, [1 2]);
finite_order = finite_idx(sort_pos);
nan_order = unit_index(~finite_depth);

order = [finite_order; nan_order];
end
function area_segmentation = load_site_area_segmentation( ...
        site_rf_file, expected_probe_idx)
%% =========================================================================
% Load and validate the final area result produced by Recording_site_RF.m.
% =========================================================================

if ~isfile(site_rf_file)
    error(['Missing site RF result: %s\nRun the current Recording_site_RF.m ' ...
        'and finish its interactive area segmentation first.'], ...
        site_rf_file);
end

S = load(site_rf_file, 'site_rf');
if ~isfield(S, 'site_rf') || ~isstruct(S.site_rf)
    error('site_rf struct was not found in %s', site_rf_file);
end
site_rf = S.site_rf;

if isfield(site_rf, 'probe_idx')
    saved_probe_idx = double(site_rf.probe_idx);
    if ~isscalar(saved_probe_idx) || ~isfinite(saved_probe_idx) || ...
            saved_probe_idx ~= expected_probe_idx
        error(['Probe mismatch in %s. Expected probe %d, but ' ...
            'site_rf.probe_idx is %s.'], ...
            site_rf_file, expected_probe_idx, mat2str(saved_probe_idx));
    end
end

if ~isfield(site_rf, 'area_segmentation') || ...
        ~isstruct(site_rf.area_segmentation) || ...
        ~isscalar(site_rf.area_segmentation)
    error(['site_rf.area_segmentation is missing or invalid in %s.\n' ...
        'Rerun the current Recording_site_RF.m and complete area naming.'], ...
        site_rf_file);
end

area_segmentation = validate_area_segmentation( ...
    site_rf.area_segmentation, site_rf_file);
end


function seg = validate_area_segmentation(seg, source_file)
%% =========================================================================
% Validate and normalize the final depth segmentation saved by site RF.
% =========================================================================

required_fields = { ...
    'n_regions', ...
    'boundaries_um', ...
    'boundary_is_program_defined', ...
    'region_names', ...
    'region_depth_ranges_um', ...
    'site_assignment_rule'};

for k = 1:numel(required_fields)
    f = required_fields{k};
    if ~isfield(seg, f)
        error('Missing area_segmentation.%s in %s', f, source_file);
    end
end

n_regions = double(seg.n_regions);
if ~isscalar(n_regions) || ~isfinite(n_regions) || ...
        n_regions < 1 || n_regions ~= round(n_regions)
    error('area_segmentation.n_regions must be one positive integer in %s', ...
        source_file);
end

boundaries = double(seg.boundaries_um(:)');
if numel(boundaries) ~= n_regions - 1
    error(['area_segmentation.boundaries_um must contain n_regions-1 ' ...
        'values in %s.'], source_file);
end
if any(~isfinite(boundaries)) || ...
        any(diff(boundaries) <= 0)
    error(['area_segmentation.boundaries_um must be finite and strictly ' ...
        'increasing in %s.'], source_file);
end

region_names = normalize_region_names( ...
    seg.region_names, n_regions, source_file);

ranges = double(seg.region_depth_ranges_um);
if ~isequal(size(ranges), [n_regions, 2]) || ...
        any(~isfinite(ranges(:)))
    error(['area_segmentation.region_depth_ranges_um must be a finite ' ...
        'n_regions-by-2 matrix in %s.'], source_file);
end
if any(ranges(:,2) < ranges(:,1))
    error('One or more saved region depth ranges are reversed in %s.', ...
        source_file);
end

expected_edges = [ranges(1,1), boundaries, ranges(end,2)];
expected_ranges = [expected_edges(1:end-1)', expected_edges(2:end)'];
scale_um = max([1; abs(expected_ranges(:)); abs(ranges(:))]);
tol_um = max(1e-6, 1e-9 * scale_um);

if any(abs(ranges(:) - expected_ranges(:)) > tol_um)
    error(['Saved region_depth_ranges_um is inconsistent with ' ...
        'boundaries_um in %s.'], source_file);
end

is_program = seg.boundary_is_program_defined;
if ~(islogical(is_program) || isnumeric(is_program)) || ...
        ~isscalar(is_program) || ~isfinite(double(is_program)) || ...
        ~ismember(double(is_program), [0 1])
    error(['area_segmentation.boundary_is_program_defined must be a ' ...
        'logical scalar in %s.'], source_file);
end

rule = seg.site_assignment_rule;
if isstring(rule) && isscalar(rule)
    rule = char(rule);
end
if ~ischar(rule) || isempty(strtrim(rule))
    error('area_segmentation.site_assignment_rule is invalid in %s.', ...
        source_file);
end

seg.n_regions = n_regions;
seg.boundaries_um = boundaries;
seg.boundary_is_program_defined = logical(is_program);
seg.region_names = region_names;
seg.region_depth_ranges_um = ranges;
seg.site_assignment_rule = rule;
end


function names = normalize_region_names(raw_names, n_regions, source_file)
%% =========================================================================
% Normalize saved area names to one n_regions-by-1 cell array of char vectors.
% =========================================================================

if isstring(raw_names)
    raw_names = cellstr(raw_names(:));
elseif ischar(raw_names)
    raw_names = cellstr(raw_names);
elseif iscell(raw_names)
    raw_names = raw_names(:);
else
    error('area_segmentation.region_names has unsupported type in %s.', ...
        source_file);
end

if numel(raw_names) ~= n_regions
    error(['area_segmentation.region_names must contain exactly ' ...
        'n_regions names in %s.'], source_file);
end

names = cell(n_regions, 1);
for k = 1:n_regions
    value = raw_names{k};
    if isstring(value) && isscalar(value)
        value = char(value);
    end
    if ~ischar(value)
        error('Region name %d is not text in %s.', k, source_file);
    end
    value = strtrim(value);
    if isempty(value)
        error('Region name %d is empty in %s.', k, source_file);
    end
    names{k} = value;
end
end


function validate_unit_ids_and_depths(unit_rf, probe_idx, ksDir)
%% =========================================================================
% unit_ids are the stable key used later to match the same neurons.
% Depth is required for every unit; any NaN/Inf depth stops the run.
% =========================================================================

unit_ids = unit_rf.unit_ids(:);
unit_depth_um = double(unit_rf.unit_depth_um(:));
nUnit = numel(unit_ids);

% compute_unit_rf_from_bined_run already performs the raw_count row-count
% check. Retain this local check because unit_ids/depth are the two vectors
% used directly for area labeling.
if numel(unit_depth_um) ~= nUnit
    error(['unit_depth_um length does not match unit_ids in probe %d:\n  %s'], ...
        probe_idx, ksDir);
end

if ~isnumeric(unit_ids) || any(~isfinite(double(unit_ids)))
    error('unit_ids must be finite numeric values in probe %d:\n  %s', ...
        probe_idx, ksDir);
end

if numel(unique(unit_ids)) ~= nUnit
    error(['unit_ids contains duplicate values, so neurons cannot be ' ...
        'matched uniquely in probe %d:\n  %s'], probe_idx, ksDir);
end

bad_depth = ~isfinite(unit_depth_um);
if any(bad_depth)
    bad_idx = find(bad_depth);
    show_idx = bad_idx(1:min(20, numel(bad_idx)));
    error(['NaN/Inf unit_depth_um found in probe %d. Processing stopped ' ...
        'so the upstream depth metadata can be checked.\n' ...
        'Affected unit_ids (up to 20): %s\nKilosort folder:\n  %s'], ...
        probe_idx, ...
        mat2str(double(unit_ids(show_idx))'), ...
        ksDir);
end

end


function [area_id, area_name] = assign_units_to_regions( ...
        unit_depth_um, boundaries_um, region_names)
%% =========================================================================
% Match Recording_site_RF.m exactly:
% [lower, upper), final region includes maximum, and a unit exactly on a
% boundary belongs to the larger-depth region.
% =========================================================================

unit_depth_um = double(unit_depth_um(:));
boundaries_um = double(boundaries_um(:));
nUnit = numel(unit_depth_um);
n_regions = numel(region_names);

area_id = zeros(nUnit, 1);
area_name = cell(nUnit, 1);

for u = 1:nUnit
    this_id = 1 + sum(unit_depth_um(u) >= boundaries_um);
    this_id = min(max(this_id, 1), n_regions);
    area_id(u) = this_id;
    area_name{u} = region_names{this_id};
end
end
