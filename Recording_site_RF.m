%% =========================================================================
% Recording_site_RF
%
% Purpose
% -------
% Compute one receptive field (RF) for every saved AP recording site.
%
% Data flow
% ---------
% 1. Load an existing CatGT *_tcat.imec#.ap.bin file (CatGT is not run here).
% 2. Read AP channel count, 0-based acquisition channel IDs, sampling rate,
%    and site depth from the matching AP .meta file.
% 3. Estimate one negative MAD threshold per AP site from the first part of
%    the recording, then run the unchanged old GPU detector only on the
%    original AP batches that overlap RF windows (plus boundary-state data).
% 4. Load NIDQ marker times from eventunit_time.mat. For each probe, map the
%    complete marker vector from the NIDQ clock to that probe's AP clock with
%    TPrime. Reuse an existing TPrime output when available.
% 5. Count site threshold events between the actual stimulus-start and
%    stimulus-end markers for every completed RF trial. Counts are not divided
%    by trial duration, matching the response used by RF_analysis.m.
% 6. Compute RF maps and Gaussian fits with the same functions currently used
%    by RF_analysis.m.
% 7. Ask the user how many continuous depth regions are expected. Estimate
%    exactly that many regions with multivariable piecewise-linear fitting,
%    then interactively accept, adjust, or restore the program boundaries.
% 8. Ask the user to name the regions and enter one RGB color per region from
%    small to large depth. Assign every finite-depth site to one region and
%    save names, colors, and segmentation evidence.
% 	 Suggested palette for up to four groups:
% 	 blue   = [0.0000 0.4470 0.7410]   (original group/probe color 1)
% 	 orange = [0.8500 0.3250 0.0980]   (original group/probe color 2)
% 	 green  = [0.4660 0.6740 0.1880]
% 	 purple = [0.4940 0.1840 0.5560]
% 9. Save site_rf_results.mat, an all-site depth-sorted 2-D RF map with
%    region-colored borders/legend, and one two-panel 3-D area figure
%    (centers and 95% RF ellipses) as PNG and FIG.
%
% Main output fields
% ------------------
% site_rf.site_ids               0-based acquisition channel IDs
% site_rf.site_depth_um          depth in um; depth 0 is at the probe tip
% site_rf.response_count_trial   site x RF trial threshold-event counts
% site_rf.stim_duration_trial    actual marker-to-marker duration per trial
% site_rf.site_threshold_adc     per-site threshold in raw AP ADC counts
% site_rf.xPos_trial
% site_rf.yPos_trial
% site_rf.stimsize_trial
% site_rf.rfs.map                site x y-position x x-position
% site_rf.rfs.x
% site_rf.rfs.y
% site_rf.rfstimsize
% site_rf.fit.center             site x 2 [x center, y center]
% site_rf.fit.size               site x 2 full 95% RF width
% site_rf.fit.rsquare
% site_rf.fit.params             [amp, x0, y0, sx, sy, offset]
% site_rf.site_area_id           numeric area index; small to large depth
% site_rf.site_area_name         area name for every finite-depth site
% site_rf.site_area_color_rgb    site x 3 assigned region RGB color
% site_rf.area_segmentation      final boundaries, ranges, names, evidence
%   .region_colors_rgb           region x 3 RGB; small to large depth
% site_rf.plot.depth_desc_order
% site_rf.plot.RF_R2_threshold
%
% Required existing inputs
% ------------------------
% catgt_<run_g>/eventunit_time.mat
% catgt_<run_g>/stiminfo.mat
% catgt_<run_g>/<run_g>_imec#/<run_g>_tcat.imec#.ap.bin
% matching .ap.meta
% Expo XML files and ReadExpoXML.m
%
% TPrime is only run when the per-probe mapped-marker output is absent (or
% force_rerun_tprime=true). Running TPrime also requires the AP and NIDQ
% sync-edge txt files generated previously by CatGT.
% =========================================================================

clc;
clear;

addpath(genpath(fullfile('.', 'expo_tools')));
addpath(genpath(fullfile('.', 'utils')));


%% ----------------------- User parameters -----------------------

root_folder = 'I:\np_data';
runName     = 'RafiL001p0120';
runind      = 1;
probes      = [0,1];
expo_folder = 'I:\expo_data';

% RF run to analyze. The complete block order is read from stiminfo.mat.
rf_stim_tag = '[RFG_coarse2dg_99_4_150isi]';

% First retained stimTag block after the one omitted/bad Expo recording.
% Example: a bad Expo occurred between retained blocks 2 and 3 -> set 3.
% Leave empty only when no Expo block was omitted from stimTag.
bad_expoind = 3;

% Old Area-seg threshold-event settings.
threshold_factor = -4;
deadtime_samples = 52;
threshold_pre_time_s = 2;
threshold_batch_time_s = 0.5;

% Sites with fit R2 >= this value are shown in the two-panel 3-D figure and
% are eligible for automatic boundary estimation. All sites/fits remain saved.
RF_R2_threshold = 0.5;

% Automatic area-boundary settings. The number of regions is entered later
% in the Command Window and is always obeyed exactly.
min_region_depth_um = 200;
min_valid_depths_per_region = 3;

% Relative contributions to automatic boundary estimation. X/Y share the
% center weight equally; log(X size)/log(Y size) share the size weight equally.
boundary_center_weight = 1;
boundary_size_weight = 1;

% Fixed color for every depth-boundary plane in the two-panel 3-D figure.
% This is the average of the former first blue/orange region colors. It is
% deliberately independent of the user-entered region colors. FaceAlpha
% remains 0.13, so the displayed plane stays very pale on a white background.
boundary_plane_color = [0.4250 0.3860 0.4195];

% TPrime settings. The executable is needed only when a mapped-marker output
% has not already been generated for a probe.
tprimeExe = 'D:\workfolder_adamlab\02_Projects\awake_codes\TPrime-win\TPrime.exe';
sync_period_sec = 1.0;
force_rerun_tprime = false;

% Optional explicit sync-edge txt files. Leave empty for automatic lookup.
manual_nidq_sync_txt = '';
maxProbeIdx = max(probes);
manual_ap_sync_txt = cell(1, maxProbeIdx + 1);
manual_ap_sync_txt(:) = {''};

% Existing per-probe RF result is overwritten when true.
force_overwrite_output = true;


%% ----------------------- Build shared session paths -----------------------

run_g        = sprintf('%s_g%d', runName, runind);
destRoot     = fullfile(root_folder, run_g);
catgt_folder = fullfile(destRoot, ['catgt_' run_g]);

event_file   = fullfile(catgt_folder, 'eventunit_time.mat');
stiminfo_file = fullfile(catgt_folder, 'stiminfo.mat');

fprintf('destRoot     : %s\n', destRoot);
fprintf('catgt_folder : %s\n', catgt_folder);
fprintf('event file   : %s\n', event_file);
fprintf('stiminfo file: %s\n', stiminfo_file);
fprintf('RF stim tag  : %s\n', rf_stim_tag);
fprintf('RF R2 cutoff : %.6g\n', RF_R2_threshold);
fprintf('Min area width: %.6g um\n', min_region_depth_um);
fprintf('Min valid depths/area: %d\n', min_valid_depths_per_region);


%% ----------------------- Basic checks -----------------------

if exist('ReadExpoXML', 'file') ~= 2
    error('ReadExpoXML.m was not found on the MATLAB path.');
end

if ~isfile(event_file)
    error('Missing eventunit_time.mat: %s', event_file);
end

if ~isfile(stiminfo_file)
    error('Missing stiminfo.mat: %s', stiminfo_file);
end

if ~isscalar(threshold_factor) || ~isfinite(threshold_factor) || threshold_factor >= 0
    error('threshold_factor must be one finite negative scalar.');
end

if ~isscalar(deadtime_samples) || deadtime_samples < 1 || ...
        deadtime_samples ~= round(deadtime_samples)
    error('deadtime_samples must be a positive integer.');
end

if ~isscalar(threshold_pre_time_s) || ~isfinite(threshold_pre_time_s) || ...
        threshold_pre_time_s <= 0
    error('threshold_pre_time_s must be one finite positive scalar.');
end

if ~isscalar(threshold_batch_time_s) || ...
        ~isfinite(threshold_batch_time_s) || threshold_batch_time_s <= 0
    error('threshold_batch_time_s must be one finite positive scalar.');
end

if ~isscalar(RF_R2_threshold) || ~isfinite(RF_R2_threshold)
    error('RF_R2_threshold must be one finite scalar.');
end

if ~isscalar(min_region_depth_um) || ~isfinite(min_region_depth_um) || ...
        min_region_depth_um < 0
    error('min_region_depth_um must be one finite nonnegative scalar.');
end

if ~isscalar(min_valid_depths_per_region) || ...
        min_valid_depths_per_region < 2 || ...
        min_valid_depths_per_region ~= round(min_valid_depths_per_region)
    error('min_valid_depths_per_region must be an integer >= 2.');
end

if ~isscalar(boundary_center_weight) || ...
        ~isfinite(boundary_center_weight) || boundary_center_weight < 0 || ...
        ~isscalar(boundary_size_weight) || ...
        ~isfinite(boundary_size_weight) || boundary_size_weight < 0 || ...
        (boundary_center_weight == 0 && boundary_size_weight == 0)
    error(['Boundary weights must be finite nonnegative scalars and at ' ...
        'least one weight must be positive.']);
end

validate_rgb_triplet(boundary_plane_color, 'boundary_plane_color');


%% ----------------------- Load shared NIDQ markers -----------------------

E = load(event_file, 'eventunit_time');
if ~isfield(E, 'eventunit_time')
    error('eventunit_time was not found in %s', event_file);
end
if ~isnumeric(E.eventunit_time) || size(E.eventunit_time, 2) < 2
    error('eventunit_time must be a numeric matrix with at least two columns.');
end

marker_times_nidq_s = double(E.eventunit_time(:, 2));
if isempty(marker_times_nidq_s) || any(~isfinite(marker_times_nidq_s))
    error('eventunit_time contains no valid finite marker times.');
end
nAllMarkers = numel(marker_times_nidq_s);


%% ----------------------- Load current trial stimulus information -----------------------

S = load(stiminfo_file, 'stiminfo');
if ~isfield(S, 'stiminfo') || ~iscell(S.stiminfo) || numel(S.stiminfo) < 2
    error('stiminfo.mat does not contain the expected stiminfo cell array.');
end

stiminfo = S.stiminfo;
stimTag = normalize_stim_tags(stiminfo{end});
run_stiminfo = stiminfo(1:end-1);

if numel(run_stiminfo) ~= numel(stimTag)
    error(['stiminfo run count does not match the number of tags stored in ' ...
        'stiminfo{end}.']);
end

rf_block_idx = find(strcmp(stimTag, rf_stim_tag));
if isempty(rf_block_idx)
    error('rf_stim_tag was not found in stiminfo.mat: %s', rf_stim_tag);
end
if numel(rf_block_idx) > 1
    error('Duplicate rf_stim_tag found in stiminfo.mat: %s', rf_stim_tag);
end

if ~isempty(bad_expoind) && ...
        (~isscalar(bad_expoind) || ~isfinite(bad_expoind) || ...
        bad_expoind ~= round(bad_expoind) || bad_expoind < 1 || ...
        bad_expoind > numel(stimTag))
    error('bad_expoind must be empty or one valid stimTag block index.');
end

rf_trial_info = run_stiminfo{rf_block_idx};
required_rf_fields = {'xPos', 'yPos', 'stimsize'};
for k = 1:numel(required_rf_fields)
    if ~isstruct(rf_trial_info) || ~isfield(rf_trial_info, required_rf_fields{k})
        error('RF stiminfo is missing field: %s', required_rf_fields{k});
    end
end

xPos_trial = double(rf_trial_info.xPos(:));
yPos_trial = double(rf_trial_info.yPos(:));
stimsize_trial = double(rf_trial_info.stimsize(:));


%% ----------------------- Read Expo trial-marker definitions -----------------------

expo_file = cell(1, numel(stimTag));
stimindex_persexpo = cell(1, numel(stimTag));
event_perexpo = zeros(1, numel(stimTag));

for i = 1:numel(stimTag)
    expo_file{i} = fullfile(expo_folder, sprintf('%s%s.xml', run_g, stimTag{i}));
    if ~isfile(expo_file{i})
        error('Expo XML file does not exist: %s', expo_file{i});
    end

    expo_data = ReadExpoXML(expo_file{i});
    [stimindex_persexpo{i}, eventtime_this, ~, ~] = ...
        getExpo_pulses_fix(expo_data, 'Fixation on', 'Reward', ...
        'Ns fixation', 'fixation-start', 1);

    event_perexpo(i) = numel(eventtime_this);

    fprintf('Expo block %d: %s\n', i, stimTag{i});
    fprintf('  #completed stimulus trials = %d\n', numel(stimindex_persexpo{i}));
    fprintf('  #marker events             = %d\n', event_perexpo(i));
end


%% ----------------------- Compute marker block boundaries -----------------------

% event_perexpo contains every retained Expo block, so the one session-wide
% shift can still be computed from the complete marker totals.
cumCounts = [0, cumsum(event_perexpo)];
shift = nAllMarkers - cumCounts(end);

if isempty(bad_expoind)
    if shift ~= 0
        error(['bad_expoind is empty, but NIDQ and retained Expo marker ' ...
            'counts differ by %d.'], shift);
    end
elseif shift < 0
    error(['Retained Expo marker count exceeds the NIDQ marker count by %d. ' ...
        'A missing Expo block cannot explain this.'], -shift);
end

occStart = zeros(1, numel(event_perexpo));
occEnd   = zeros(1, numel(event_perexpo));

for k = 1:numel(event_perexpo)
    if ~isempty(bad_expoind) && k >= bad_expoind
        occStart(k) = cumCounts(k)   + 1 + shift;
        occEnd(k)   = cumCounts(k+1) + shift;
    else
        occStart(k) = cumCounts(k)   + 1;
        occEnd(k)   = cumCounts(k+1);
    end

    if occStart(k) < 1 || occEnd(k) > nAllMarkers || occStart(k) > occEnd(k)
        error('Invalid marker range for block %d: [%d, %d] of %d markers.', ...
            k, occStart(k), occEnd(k), nAllMarkers);
    end
end


%% ----------------------- Validate RF trial vectors -----------------------

rf_stim_indices = double(stimindex_persexpo{rf_block_idx}(:));
nTrial = numel(rf_stim_indices);

if numel(xPos_trial) ~= nTrial || numel(yPos_trial) ~= nTrial || ...
        numel(stimsize_trial) ~= nTrial
    error(['RF trial count mismatch. Expo has %d completed RF trials; ' ...
        'stiminfo x/y/stimsize lengths are %d/%d/%d.'], ...
        nTrial, numel(xPos_trial), numel(yPos_trial), numel(stimsize_trial));
end

rfstimsize = get_single_stimsize(stimsize_trial);


%% ----------------------- Process each probe -----------------------

for ip = 1:numel(probes)
    thisProbe = probes(ip);
    imecStr = sprintf('imec%d', thisProbe);

    probe_folder = fullfile(catgt_folder, [run_g '_' imecStr]);
    ap_bin_file = fullfile(probe_folder, ...
        [run_g '_tcat.' imecStr '.ap.bin']);
    ap_meta_file = [ap_bin_file(1:end-3) 'meta'];

    out_mat = fullfile(probe_folder, 'site_rf_results.mat');
    out_map_png = fullfile(probe_folder, 'all_site_rf_map_depth_desc.png');
    out_area_png = fullfile(probe_folder, 'site_rf_area_depth_3d.png');
    out_area_fig = fullfile(probe_folder, 'site_rf_area_depth_3d.fig');

    fprintf('\n============================================================\n');
    fprintf('Processing probe %d\n', thisProbe);
    fprintf('probe folder: %s\n', probe_folder);
    fprintf('AP bin      : %s\n', ap_bin_file);
    fprintf('AP meta     : %s\n', ap_meta_file);
    fprintf('============================================================\n');

    if ~isfolder(probe_folder)
        error('Probe folder does not exist: %s', probe_folder);
    end
    if ~isfile(ap_bin_file)
        error('AP bin file does not exist: %s', ap_bin_file);
    end
    if ~isfile(ap_meta_file)
        error('AP meta file does not exist: %s', ap_meta_file);
    end

    if isfile(out_mat) && ~force_overwrite_output
        fprintf('Output exists and overwrite is disabled; skipping probe %d:\n  %s\n', ...
            thisProbe, out_mat);
        continue;
    end

    %% ---- Read AP metadata and recording-site map ----

    ap_meta = ReadMeta_local(ap_meta_file, '');
    sr_ap = get_required_meta_number(ap_meta, 'imSampRate', ap_meta_file);
    nSavedChans = round(get_required_meta_number(ap_meta, 'nSavedChans', ap_meta_file));
    [nAP, ~, ~] = ChannelCountsIM_local(ap_meta);

    if nAP < 1 || nAP ~= round(nAP) || nAP > nSavedChans
        error('Invalid AP channel count %g for nSavedChans=%d.', nAP, nSavedChans);
    end

    [~, probe_map] = get_probe_scale_and_map(ap_meta_file, nAP);
    site_ids = double(probe_map.acq_channel_0based(:));
    site_depth_um = double(probe_map.depth_um(:));

    if numel(site_ids) ~= nAP || numel(site_depth_um) ~= nAP
        error('AP site map length does not match nAP=%d.', nAP);
    end

    fprintf('AP sample rate: %.10g Hz\n', sr_ap);
    fprintf('nSavedChans  : %d\n', nSavedChans);
    fprintf('nAP sites    : %d\n', nAP);

    %% ---- Map all NIDQ markers to this probe's AP clock ----

    tprime_out_txt = fullfile(probe_folder, ...
        'tprime_output_marker_times_on_probe.txt');

    if ~isfile(tprime_out_txt) || force_rerun_tprime
        this_manual_ap_sync = manual_ap_sync_txt{thisProbe + 1};
        ap_sync_txt = find_probe_ap_sync_txt( ...
            probe_folder, imecStr, this_manual_ap_sync);
        nidq_sync_txt = find_nidq_sync_txt( ...
            catgt_folder, manual_nidq_sync_txt);

        if ~isfile(tprimeExe)
            error('TPrime executable does not exist: %s', tprimeExe);
        end

        tprime_in_txt = fullfile(probe_folder, ...
            'tprime_input_nidq_marker_times.txt');
        write_times_txt(tprime_in_txt, marker_times_nidq_s);

        [status, cmdout] = run_tprime( ...
            tprimeExe, sync_period_sec, ...
            ap_sync_txt, nidq_sync_txt, ...
            tprime_in_txt, tprime_out_txt);

        if status ~= 0
            error('TPrime failed for probe %d.\nOutput:\n%s', thisProbe, cmdout);
        end
    else
        fprintf('Using existing TPrime output:\n  %s\n', tprime_out_txt);
    end

    marker_times_ap_s = read_times_txt(tprime_out_txt);
    if numel(marker_times_ap_s) ~= nAllMarkers
        error(['TPrime output marker count mismatch for probe %d. ' ...
            'Expected %d, got %d. File: %s'], ...
            thisProbe, nAllMarkers, numel(marker_times_ap_s), tprime_out_txt);
    end

    %% ---- Get actual RF stimulus windows in this AP clock ----

    block_marker_times_ap_s = marker_times_ap_s( ...
        occStart(rf_block_idx):occEnd(rf_block_idx));

    if any(rf_stim_indices < 1) || ...
            any(rf_stim_indices ~= round(rf_stim_indices)) || ...
            any(rf_stim_indices + 1 > numel(block_marker_times_ap_s))
        error('RF stimulus marker indices are outside the mapped RF marker block.');
    end

    stim_start_ap_s = block_marker_times_ap_s(rf_stim_indices);
    stim_end_ap_s   = block_marker_times_ap_s(rf_stim_indices + 1);
    stim_duration_trial = stim_end_ap_s - stim_start_ap_s;

    if any(~isfinite(stim_duration_trial)) || any(stim_duration_trial <= 0)
        error('RF marker windows contain a non-finite or non-positive duration.');
    end

    %% ---- Run the old detector only on AP batches needed by RF trials ----

    [response_count_trial, site_threshold_adc, ap_read_stats] = ...
        threshold_count_rf_windows_hm( ...
        ap_bin_file, threshold_factor, ...
        nSavedChans, nAP, sr_ap, ...
        deadtime_samples, threshold_pre_time_s, ...
        threshold_batch_time_s, stim_start_ap_s, stim_end_ap_s);

    %% ---- Compute RF map and fit exactly as in RF_analysis.m ----

    [RFmap, unique_x, unique_y] = compute_rf_map( ...
        response_count_trial, xPos_trial, yPos_trial);

    fit_results = fitGaussianHeatmaps( ...
        RFmap, unique_x, unique_y, rfstimsize);

    %% ---- Build and save site-level RF output ----

    site_rf = struct();
    site_rf.rf_stim_tag = rf_stim_tag;
    site_rf.bad_expoind = bad_expoind;
    site_rf.marker_shift = shift;
    site_rf.probe_idx = thisProbe;
    site_rf.site_ids = site_ids;
    site_rf.site_depth_um = site_depth_um;
    site_rf.site_threshold_adc = site_threshold_adc;
    site_rf.response_count_trial = response_count_trial;
    site_rf.stim_duration_trial = stim_duration_trial(:);
    site_rf.xPos_trial = xPos_trial;
    site_rf.yPos_trial = yPos_trial;
    site_rf.stimsize_trial = stimsize_trial;
    site_rf.rfs = struct();
    site_rf.rfs.map = RFmap;
    site_rf.rfs.x = unique_x;
    site_rf.rfs.y = unique_y;
    site_rf.rfstimsize = rfstimsize;
    site_rf.fit = fit_results;
    site_rf.plot = struct();
    site_rf.plot.depth_desc_order = get_depth_desc_order(site_depth_um, site_ids);
    site_rf.plot.RF_R2_threshold = RF_R2_threshold;
    site_rf.plot.all_site_rf_map_depth_desc_png = out_map_png;
    site_rf.plot.area_depth_3d_png = out_area_png;
    site_rf.plot.area_depth_3d_fig = out_area_fig;
    site_rf.threshold_factor = threshold_factor;
    site_rf.deadtime_samples = deadtime_samples;
    site_rf.threshold_pre_time_s = threshold_pre_time_s;
    site_rf.threshold_batch_time_s = threshold_batch_time_s;
    site_rf.ap_read_stats = ap_read_stats;
    site_rf.sr_ap = sr_ap;
    site_rf.source_ap_bin = ap_bin_file;
    site_rf.source_ap_meta = ap_meta_file;
    site_rf.tprime_marker_file = tprime_out_txt;

    %% ---- Interactively estimate, confirm, and name depth regions ----

    [area_segmentation, site_area_id, site_area_name, final_area_fig] = ...
        interactively_segment_site_rf_areas( ...
        site_rf, RF_R2_threshold, min_region_depth_um, ...
        min_valid_depths_per_region, boundary_center_weight, ...
        boundary_size_weight, boundary_plane_color);

    site_rf.area_segmentation = area_segmentation;
    site_rf.site_area_id = site_area_id;
    site_rf.site_area_name = site_area_name;
    site_rf.site_area_color_rgb = assign_site_region_colors( ...
        site_area_id, area_segmentation.region_colors_rgb);

    save(out_mat, 'site_rf');
    plot_rf_map_depth_desc(site_rf, out_map_png);

    print(final_area_fig, out_area_png, '-dpng', '-r300');
    set(final_area_fig, 'Visible', 'on');
    savefig(final_area_fig, out_area_fig);
    close(final_area_fig);

    fprintf('Saved:\n');
    fprintf('  %s\n', out_mat);
    fprintf('  %s\n', out_map_png);
    fprintf('  %s\n', out_area_png);
    fprintf('  %s\n', out_area_fig);

    close all;
end

fprintf('\nRecording-site RF analysis finished.\n');


%% ======================= Local functions =======================

function tags = normalize_stim_tags(tags_in)
% Normalize the stiminfo{end} tag container to a row cell array of char.

if ischar(tags_in)
    tags = {tags_in};
elseif isstring(tags_in)
    tags = cellstr(tags_in(:)');
elseif iscell(tags_in)
    tags = tags_in(:)';
    for k = 1:numel(tags)
        if isstring(tags{k}) && isscalar(tags{k})
            tags{k} = char(tags{k});
        end
        if ~ischar(tags{k})
            error('Every stimulus tag in stiminfo{end} must be text.');
        end
    end
else
    error('stiminfo{end} must contain stimulus tag text.');
end
end


function val = get_required_meta_number(meta, key, meta_file)
if ~isfield(meta, key)
    error('Meta key %s was not found in %s.', key, meta_file);
end

val = str2double(meta.(key));
if ~isscalar(val) || ~isfinite(val)
    error('Meta key %s is not one finite number in %s.', key, meta_file);
end
end


function [response_count_trial, site_threshold_adc, read_stats] = ...
        threshold_count_rf_windows_hm(apfn, thresh_fac, ...
        nSavedChans, nAP, sr_ap, deadtime, pre_time_s, batch_time_s, ...
        stim_start_ap_s, stim_end_ap_s)
% Run the inherited Area-seg threshold method without scanning the whole AP.
%
% Numerical behavior retained from threshold_detection_hm:
%   1) threshold = median + MAD * (threshold_factor * 1.482), estimated from
%      the same initial pre_time_s segment;
%   2) threshold_detect_GPU is unchanged;
%   3) post-baseline batches keep the same size and global boundaries;
%   4) the same dead-time state is passed between consecutive batches;
%   5) trial counts use the same AP time conversion and [start,end) rule.
%
% The only acceleration is disk selection: post-baseline AP batches that do
% not overlap any RF trial are skipped. When processing resumes after a gap,
% the immediately preceding full batch is read only to reconstruct the exact
% dead-time state at the next original batch boundary.

stim_start_ap_s = double(stim_start_ap_s(:));
stim_end_ap_s = double(stim_end_ap_s(:));
nTrial = numel(stim_start_ap_s);

if nTrial < 1 || numel(stim_end_ap_s) ~= nTrial
    error('RF stimulus start/end vectors are empty or have different lengths.');
end
if any(~isfinite(stim_start_ap_s)) || any(~isfinite(stim_end_ap_s)) || ...
        any(stim_start_ap_s < 0) || any(stim_end_ap_s <= stim_start_ap_s)
    error('RF stimulus windows must contain finite times with 0 <= start < end.');
end

mad_mul = thresh_fac * 1.482;
d_size = max(1, round(sr_ap * batch_time_s));
pre_batch = max(1, round(sr_ap * pre_time_s));

fni = dir(apfn);
if numel(fni) ~= 1
    error('AP bin file was not found or was ambiguous: %s', apfn);
end

n_int16 = fni.bytes / 2;
if rem(n_int16, nSavedChans) ~= 0
    error(['AP file size is not divisible by nSavedChans.\n' ...
        'File: %s\nnSavedChans: %d'], apfn, nSavedChans);
end

n_time = n_int16 / nSavedChans;
if n_time >= 2^31
    error('AP recording is too long for the inherited int32 event index format.');
end
if max(stim_end_ap_s) > n_time / sr_ap
    error('At least one RF marker window extends beyond the AP recording.');
end

pre_batch = min(pre_batch, n_time);
if d_size < 2 * (deadtime - 1)
    error(['The inherited GPU batch is too short to reconstruct an exact ' ...
        'dead-time state after skipped AP data.']);
end

fid = fopen(apfn, 'r');
if fid == -1
    error('Cannot open AP bin file: %s', apfn);
end
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

%% Estimate thresholds and process the initial segment exactly as before.

data = read_ap_samples_gpu( ...
    fid, apfn, 0, pre_batch, nSavedChans, nAP);
site_threshold_gpu = median(data, 1) + mad(data, 1, 1) * mad_mul;
site_threshold_adc = double(gather(site_threshold_gpu(:)));

pre = zeros(deadtime - 1, nAP, 'logical', 'gpuArray');
[detected, pre_after_baseline] = threshold_detect_GPU( ...
    data, site_threshold_gpu, deadtime, pre, size(data, 1));

[baseline_event_sample, ~] = find(detected);
n_baseline_events = numel(baseline_event_sample);
clear baseline_event_sample;
pre_time_actual_s = size(data, 1) / sr_ap;
mean_events = n_baseline_events / (nAP * pre_time_actual_s);

fprintf('Found %.3f events/s/site in threshold-estimation batch.\n', mean_events);
fprintf('Press Ctrl+C now to abort if threshold_factor should be changed.\n');

response_count_trial = zeros(nAP, nTrial);
response_count_trial = add_detected_events_to_trials( ...
    response_count_trial, detected, 0, sr_ap, ...
    stim_start_ap_s, stim_end_ap_s);

clear data detected pre;

%% Select the original post-baseline batches that can contain RF events.

n_post_samples = n_time - pre_batch;
n_post_batches = ceil(n_post_samples / d_size);
needed_mask = false(1, n_post_batches);

for t = 1:nTrial
    % The one-sample margins make batch selection conservative at floating-
    % point time/sample boundaries. Final inclusion still uses the exact old
    % event_time >= start & event_time < end comparisons below.
    select_start0 = max(0, floor(stim_start_ap_s(t) * sr_ap) - 1);
    select_end0 = min(n_time, ceil(stim_end_ap_s(t) * sr_ap) + 1);

    post_start0 = max(select_start0, pre_batch);
    post_end0 = select_end0;
    if post_end0 <= post_start0
        continue;
    end

    first_batch = floor((post_start0 - pre_batch) / d_size) + 1;
    last_batch = floor((post_end0 - 1 - pre_batch) / d_size) + 1;
    needed_mask(first_batch:last_batch) = true;
end

needed_batches = find(needed_mask);
n_context_batches = 0;
n_ap_samples_read = pre_batch;
last_processed_batch = 0;
pre_after_processed = pre_after_baseline;

for i = 1:numel(needed_batches)
    batch_idx = needed_batches(i);

    if batch_idx == 1
        % This is the first original post-baseline batch; its exact incoming
        % state is the output state from the threshold-estimation segment.
        pre_in = pre_after_baseline;
    elseif last_processed_batch == batch_idx - 1
        % Consecutive original batches retain the old continuous state.
        pre_in = pre_after_processed;
    else
        % The preceding original batch is long relative to deadtime, so its
        % final deadtime-1 output samples are independent of its own incoming
        % state. Processing that full batch reconstructs exactly the state
        % that the old complete-file scan would pass into batch_idx.
        context_idx = batch_idx - 1;
        context_start0 = pre_batch + (context_idx - 1) * d_size;
        context_n = min(d_size, n_time - context_start0);

        context_data = read_ap_samples_gpu( ...
            fid, apfn, context_start0, context_n, nSavedChans, nAP);
        context_pre = zeros(deadtime - 1, nAP, 'logical', 'gpuArray');
        [~, pre_in] = threshold_detect_GPU( ...
            context_data, site_threshold_gpu, deadtime, ...
            context_pre, size(context_data, 1));

        n_context_batches = n_context_batches + 1;
        n_ap_samples_read = n_ap_samples_read + context_n;
        clear context_data context_pre;
    end

    batch_start0 = pre_batch + (batch_idx - 1) * d_size;
    batch_n = min(d_size, n_time - batch_start0);
    data = read_ap_samples_gpu( ...
        fid, apfn, batch_start0, batch_n, nSavedChans, nAP);

    [detected, pre_after_processed] = threshold_detect_GPU( ...
        data, site_threshold_gpu, deadtime, pre_in, size(data, 1));

    response_count_trial = add_detected_events_to_trials( ...
        response_count_trial, detected, batch_start0, sr_ap, ...
        stim_start_ap_s, stim_end_ap_s);

    n_ap_samples_read = n_ap_samples_read + batch_n;
    last_processed_batch = batch_idx;
    clear data detected pre_in;
end

read_stats = struct();
read_stats.mode = 'RF-overlapping original AP batches only';
read_stats.total_file_samples = n_time;
read_stats.threshold_estimation_samples = pre_batch;
read_stats.detector_batch_samples = d_size;
read_stats.total_postbaseline_batches = n_post_batches;
read_stats.rf_batches_processed = numel(needed_batches);
read_stats.context_batches_processed = n_context_batches;
read_stats.ap_samples_read = n_ap_samples_read;
read_stats.ap_fraction_read = n_ap_samples_read / n_time;

fprintf(['Selective AP read processed %d/%d post-baseline batches plus %d ' ...
    'context batches (%.2f%% of full AP samples read).\n'], ...
    numel(needed_batches), n_post_batches, n_context_batches, ...
    100 * read_stats.ap_fraction_read);
end


function data = read_ap_samples_gpu( ...
        fid, apfn, start_sample_0based, nSamples, nSavedChans, nAP)
% Read one exact range of interleaved int16 AP data and retain AP rows only.

if start_sample_0based < 0 || start_sample_0based ~= round(start_sample_0based) || ...
        nSamples < 1 || nSamples ~= round(nSamples)
    error('Invalid AP sample range requested from %s.', apfn);
end

byte_offset = start_sample_0based * nSavedChans * 2;
if fseek(fid, byte_offset, 'bof') ~= 0
    error('Could not seek to AP sample %d in %s.', start_sample_0based, apfn);
end

[raw, nRead] = fread(fid, [nSavedChans nSamples], '*int16');
if nRead ~= nSavedChans * nSamples || size(raw, 1) < nAP
    error(['Incomplete AP read at sample %d: expected %d samples across ' ...
        '%d saved channels in %s.'], ...
        start_sample_0based, nSamples, nSavedChans, apfn);
end

data = gpuArray(single(raw(1:nAP, :).'));
end


function response_count_trial = add_detected_events_to_trials( ...
        response_count_trial, detected, batch_start_sample_0based, sr_ap, ...
        stim_start_ap_s, stim_end_ap_s)
% Add events with the exact old time conversion and [start,end) comparison.

[event_sample_in_batch, event_site_row] = find(detected);
if isempty(event_sample_in_batch)
    return;
end

events = double(gather([event_site_row, event_sample_in_batch]));
event_site_row = events(:, 1);
event_sample_0based = batch_start_sample_0based + events(:, 2) - 1;
event_time_ap_s = event_sample_0based ./ sr_ap;

batch_start_time_s = batch_start_sample_0based / sr_ap;
batch_end_time_s = (batch_start_sample_0based + size(detected, 1)) / sr_ap;
trial_idx = find(stim_start_ap_s < batch_end_time_s & ...
    stim_end_ap_s > batch_start_time_s);

nAP = size(response_count_trial, 1);
for i = 1:numel(trial_idx)
    t = trial_idx(i);
    take = event_time_ap_s >= stim_start_ap_s(t) & ...
        event_time_ap_s < stim_end_ap_s(t);
    if any(take)
        response_count_trial(:, t) = response_count_trial(:, t) + ...
            accumarray(event_site_row(take), 1, [nAP 1], @sum, 0);
    end
end
end


function [data, pre] = threshold_detect_GPU(data, thresh, deadtime, pre, dsize)
% Copied from the old Area-seg threshold detector.
% data is time x AP-site on the GPU. A thresholded sample suppresses all
% following thresholded samples within deadtime-1 samples on that site.

data = data < thresh;
data = [pre; data; zeros(size(pre), 'logical', 'gpuArray')];

idx = find(data);
if ~isempty(idx)
    data(unique(idx + (1:deadtime-1))) = 0;
end

data = data(deadtime:end-deadtime+1, :);
if (dsize + 2) > deadtime
    pre = data(end-deadtime+2:end, :);
end
end


function txt_file = find_probe_ap_sync_txt(probe_folder, imecStr, manual_txt)
% Copied from generate_lfp_seg_trial.m.

if ~isempty(manual_txt)
    if ~isfile(manual_txt)
        error('Manual AP sync txt does not exist: %s', manual_txt);
    end
    txt_file = manual_txt;
    return;
end

pat = fullfile(probe_folder, ['*.' imecStr '.ap.xd_*.txt']);
d = dir(pat);

if isempty(d)
    error(['No AP sync-edge txt found with pattern:' newline '%s' newline ...
        'Set manual_ap_sync_txt for this probe if needed.'], pat);
end

if numel(d) == 1
    txt_file = fullfile(d(1).folder, d(1).name);
    return;
end

fprintf('\nMultiple AP xd txt files found in %s\n', probe_folder);
for i = 1:numel(d)
    fprintf('  [%d] %s\n', i, fullfile(d(i).folder, d(i).name));
end
error('Multiple AP xd txt files found. Set manual_ap_sync_txt for this probe.');
end


function txt_file = find_nidq_sync_txt(catgt_folder, manual_txt)
% Copied from generate_lfp_seg_trial.m.

if ~isempty(manual_txt)
    if ~isfile(manual_txt)
        error('Manual NIDQ sync txt does not exist: %s', manual_txt);
    end
    txt_file = manual_txt;
    return;
end

pat = fullfile(catgt_folder, '*.nidq.xd_*.txt');
d = dir(pat);

if isempty(d)
    error(['No NIDQ sync-edge txt found with pattern:' newline '%s' newline ...
        'Set manual_nidq_sync_txt if needed.'], pat);
end

if numel(d) == 1
    txt_file = fullfile(d(1).folder, d(1).name);
    return;
end

fprintf('\nMultiple NIDQ xd txt files found in %s\n', catgt_folder);
for i = 1:numel(d)
    fprintf('  [%d] %s\n', i, fullfile(d(i).folder, d(i).name));
end
error('Multiple NIDQ xd txt files found. Set manual_nidq_sync_txt.');
end


function write_times_txt(out_file, t)
% Copied from generate_lfp_seg_trial.m.

t = double(t(:));

fid = fopen(out_file, 'w');
if fid == -1
    error('Cannot open file for writing: %s', out_file);
end
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

for i = 1:numel(t)
    fprintf(fid, '%.9f\n', t(i));
end
end


function t = read_times_txt(in_file)
% Copied from generate_lfp_seg_trial.m.

if ~isfile(in_file)
    error('Times txt file does not exist: %s', in_file);
end

fid = fopen(in_file, 'r');
if fid == -1
    error('Cannot open file for reading: %s', in_file);
end
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

t = fscanf(fid, '%f');
t = double(t(:));

if isempty(t)
    error('No times read from file: %s', in_file);
end
if any(~isfinite(t))
    error('Non-finite times found in file: %s', in_file);
end
end


function [status, cmdout] = run_tprime(tprimeExe, syncperiod, ...
        tostream_txt, fromstream_txt, events_in_txt, events_out_txt)
% Copied from generate_lfp_seg_trial.m.
% tostream is the probe AP stream; fromstream and events are in NIDQ time.

assert(isfile(tprimeExe), 'TPrime.exe does not exist: %s', tprimeExe);
assert(isfile(tostream_txt), 'tostream txt missing: %s', tostream_txt);
assert(isfile(fromstream_txt), 'fromstream txt missing: %s', fromstream_txt);
assert(isfile(events_in_txt), 'events input txt missing: %s', events_in_txt);

q = @(s) ['"' s '"'];

cmd = sprintf('%s -syncperiod=%.10g -tostream=%s -fromstream=1,%s -events=1,%s,%s', ...
    q(tprimeExe), syncperiod, q(tostream_txt), q(fromstream_txt), ...
    q(events_in_txt), q(events_out_txt));

fprintf('\nRunning TPrime:\n%s\n', cmd);
[status, cmdout] = system(cmd);

if status == 0
    fprintf('[TPrime] success\n');
else
    warning('[TPrime] failed, status=%d.\nOutput:\n%s', status, cmdout);
end
end


function [stimsynind, expo_syncs, sD, pp_idx, DO_bID, n_states, rew_idx] = ...
        getExpo_pulses_fix(expo_data, fixOn, rew, stimafter, fixstart, method)
% Copied from Area-seg/getExpo_pulses_fix.m.
% Extract Expo passes with digital-output pulses and the completed stimulus
% marker indices used by the existing Dlag/LFP segmentation programs.

matrix_start = expo_data.matrix.MatrixBaseID;
n_matrix = expo_data.matrix.NumOfBlocks;
has_DO = false(matrix_start, 1);

% Find all blocks with line-1 digital output before the matrix.
for b = 1:matrix_start
    names = expo_data.blocks.routines{1,b}.Names;
    paramsRow = expo_data.blocks.routines{1,b}.Params(1,:);
    maskName = strcmp(names, 'Digital Output');
    maskEvalue = cellfun(@(p) p.Evalues{1} == 1, paramsRow);
    idx = find(maskName & maskEvalue);
    if ~isempty(idx)
        has_DO(b) = true;
        fprintf('Found DO in block %s\n', expo_data.blocks.Names{1,b});
    end
end

DO_bID = find(has_DO) - 1;
m_counter = 0;
mDO = false;

% Check whether matrix entries contain digital outputs.
for b = matrix_start+1:matrix_start+n_matrix
    names = expo_data.blocks.routines{1,b}.Names;
    paramsRow = expo_data.blocks.routines{1,b}.Params(1,:);
    maskName = strcmp(names, 'Digital Output');
    maskEvalue = cellfun(@(p) p.Evalues{1} == 1, paramsRow);
    idx = find(maskName & maskEvalue);
    if ~isempty(idx)
        m_counter = m_counter + 1;
        mDO = true;
    end
end
fprintf('Found DO in %i of %i MATRIX entries\n\n', m_counter, n_matrix);

tempi = strcmp(expo_data.blocks.Names, rew);
reward_blockID = expo_data.blocks.IDs(tempi);
rew_idx = find(expo_data.passes.BlockIDs == reward_blockID);
fprintf('Found %i finished trials\n', size(rew_idx, 2));

tempi = strcmp(expo_data.blocks.Names, fixOn);
fixOn_ID = expo_data.blocks.IDs(tempi);

tempi = strcmp(expo_data.blocks.Names, fixstart);
fixstart = expo_data.blocks.IDs(tempi);

for n_states = 1:rew_idx(1)
    if expo_data.passes.BlockIDs(rew_idx(1)-n_states) == fixOn_ID
        break;
    end
end

fprintf('\n %s States beween %s and %s\n', num2str(n_states), fixOn, rew);
sD = 0;

for i = n_states:-1:0
    bID = expo_data.passes.BlockIDs(rew_idx(1)-i);
    if bID >= matrix_start
        blockName = 'MATRIX';
        fprintf('State: %s\t\tblockID: %i\thas DO: %i\n', blockName, bID, mDO);
        sD = sD + mDO;
    else
        blockName = expo_data.blocks.Names{1,bID+1};
        fprintf('State: %s\t\tblockID: %i\thas DO: %i\n', ...
            blockName, bID, has_DO(bID+1));
        sD = sD + has_DO(bID+1);
    end
end

fprintf('Found %i states beween %s and %s\n', n_states, fixOn, rew);
fprintf('Found %i states beween %s and %s with DO \n', sD, fixOn, rew);

pp_idx = ismember(expo_data.passes.BlockIDs, find(has_DO)-1) | ...
    expo_data.passes.BlockIDs >= matrix_start;
rew_synchs = find(expo_data.passes.BlockIDs(pp_idx) == reward_blockID);
expo_syncs = expo_data.passes.StartTimes(pp_idx);
blockIDs = expo_data.passes.BlockIDs(pp_idx);

for sD = rew_synchs(1):-1:1
    if blockIDs(sD) == fixstart
        break;
    end
end
sD = rew_synchs(1) - sD + 1;
fprintf('Corrected sD to %i states beween %s and %s with DO \n', sD, fixOn, rew);

if method == 1
    tempi = strcmp(expo_data.blocks.Names, stimafter);
    stimafter_blockID = expo_data.blocks.IDs(tempi);
    stimaftersynchs = find(expo_data.passes.BlockIDs(pp_idx) == stimafter_blockID);
    stimsynind = [stimaftersynchs-1, rew_synchs-1];
elseif method == 2
    matrix_indx = [];
    for idx = rew_synchs(1):-1:(rew_synchs(1)-sD+1)
        if blockIDs(idx) >= matrix_start
            matrix_indx = cat(1, matrix_indx, idx); %#ok<AGROW>
        end
    end
    matrix_diffwithrew = rew_synchs(1) - matrix_indx;
    stimsynind = rew_synchs - matrix_diffwithrew;
    stimsynind = reshape(stimsynind, [1, size(stimsynind,1)*size(stimsynind,2)]);
else
    error('Unsupported getExpo_pulses_fix method: %g', method);
end

stimsynind = sort(stimsynind);
end


function [uV_per_count, probe_map] = get_probe_scale_and_map(meta_file, nKeepChans)
% Copied from generate_lfp_seg_trial.m. Here nKeepChans is nAP from the
% matching AP meta file.

meta = ReadMeta_local(meta_file, '');

saved_ch_1based = OriginalChans_local(meta);
if numel(saved_ch_1based) < nKeepChans
    error('nKeepChans exceeds number of saved channels in meta.');
end
saved_ch_1based = saved_ch_1based(1:nKeepChans);

if isfield(meta, 'snsGeomMap')
    [~, ~, ~, ~, ~, depth_all, ~] = geomMapToGeom_local(meta);
elseif isfield(meta, 'snsShankMap')
    [~, ~, ~, ~, ~, depth_all, ~] = shankMapToGeom_local(meta);
else
    error('Meta lacks snsGeomMap/snsShankMap: %s', meta_file);
end

depth_all = depth_all(:);
if numel(depth_all) < nKeepChans
    error('Geometry depth array shorter than nKeepChans.');
end
depth_um = depth_all(1:nKeepChans);

fI2V = Int2VoltsIM_local(meta);
[APgain, LFgain] = ChanGainsIM_local(meta);

use_lf_gain = ~isempty(LFgain) && any(LFgain > 0);

uV_per_count = nan(nKeepChans, 1);
for i = 1:nKeepChans
    k = saved_ch_1based(i);

    if use_lf_gain && k <= numel(LFgain) && LFgain(k) > 0
        gain = LFgain(k);
    elseif k <= numel(APgain) && APgain(k) > 0
        gain = APgain(k);
    elseif k <= numel(LFgain) && LFgain(k) > 0
        gain = LFgain(k);
    else
        error('Cannot determine gain for saved channel row %d (acq idx %d).', ...
            i, k-1);
    end

    uV_per_count(i) = 1e6 * fI2V / gain;
end

probe_map = struct();
probe_map.acq_channel_0based = saved_ch_1based(:) - 1;
probe_map.depth_um = depth_um(:);
end


function meta = ReadMeta_local(metaName, path)
% Copied from generate_lfp_seg_trial.m.

fid = fopen(fullfile(path, metaName), 'r');
if fid == -1
    error('Cannot open meta file: %s', fullfile(path, metaName));
end
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

C = textscan(fid, '%[^=] = %[^\r\n]');
meta = struct();

for i = 1:length(C{1})
    tag = strtrim(C{1}{i});
    if ~isempty(tag) && tag(1) == '~'
        tag = tag(2:end);
    end
    meta.(tag) = strtrim(C{2}{i});
end
end


function fI2V = Int2VoltsIM_local(meta)
% Copied from generate_lfp_seg_trial.m.

if isfield(meta, 'imMaxInt')
    maxInt = str2double(meta.imMaxInt);
else
    maxInt = 512;
end

fI2V = str2double(meta.imAiRangeMax) / maxInt;
end


function chans = OriginalChans_local(meta)
% Copied from generate_lfp_seg_trial.m.

if strcmp(meta.snsSaveChanSubset, 'all')
    chans = (1:str2double(meta.nSavedChans))';
else
    chans = str2num(meta.snsSaveChanSubset)'; %#ok<ST2NM>
    chans = chans + 1;
end
end


function [APgain, LFgain] = ChanGainsIM_local(meta)
% Copied from generate_lfp_seg_trial.m.

np1_imro = [0,1020,1030,1200,1100,1120,1121,1122,1123,1300];

if isfield(meta, 'acqApLfSy')
    acqCountList = str2num(meta.acqApLfSy); %#ok<ST2NM>
elseif isfield(meta, 'snsApLfSy')
    acqCountList = str2num(meta.snsApLfSy); %#ok<ST2NM>
else
    error('Meta missing acqApLfSy/snsApLfSy.');
end

nAP = acqCountList(1);
nLF = acqCountList(2);

APgain = zeros(nAP, 1);
LFgain = zeros(nLF, 1);

if isfield(meta, 'imDatPrb_type')
    probeType = str2double(meta.imDatPrb_type);
else
    probeType = 0;
end

if ismember(probeType, np1_imro)
    if isfield(meta, 'typeEnabled')
        C = textscan(meta.imroTbl, '(%*s %*s %*s %d %d', ...
            'EndOfLine', ')', 'HeaderLines', 1);
    else
        C = textscan(meta.imroTbl, '(%*s %*s %*s %d %d %*s', ...
            'EndOfLine', ')', 'HeaderLines', 1);
    end

    APgain = double(cell2mat(C(1)));
    LFgain = double(cell2mat(C(2)));
else
    if isfield(meta, 'imChan0apGain')
        APgain = APgain + str2double(meta.imChan0apGain);

        if nLF > 0 && isfield(meta, 'imChan0lfGain')
            LFgain = LFgain + str2double(meta.imChan0lfGain);
        end
    elseif probeType == 1110
        currList = sscanf(meta.imroTbl, '(%d,%d,%d,%d,%d');
        APgain = APgain + currList(4);
        if nLF > 0
            LFgain = LFgain + currList(5);
        end
    elseif probeType == 21 || probeType == 24
        APgain = APgain + 80;
    elseif probeType == 2013
        APgain = APgain + 100;
    else
        warning('Unknown probe type %g, fallback gain=1.', probeType);
        APgain = APgain + 1;
        if nLF > 0
            LFgain = LFgain + 1;
        end
    end
end
end


function [nShank, shankWidth, shankPitch, shankInd, xCoord, yCoord, connected] = ...
        geomMapToGeom_local(meta)
% Copied from generate_lfp_seg_trial.m.

C = textscan(meta.snsGeomMap, '(%d:%d:%d:%d', ...
    'EndOfLine', ')', 'HeaderLines', 1);

shankInd = double(cell2mat(C(1)));
xCoord = double(cell2mat(C(2)));
yCoord = double(cell2mat(C(3)));
connected = double(cell2mat(C(4)));

geomStr = meta.snsGeomMap;
headStr = extractBefore(geomStr, ')(');
headParts = split(headStr, ',');
nShank = str2double(headParts{2});
shankWidth = str2double(headParts{4});
shankPitch = str2double(headParts{3});
end


function [nShank, shankWidth, shankPitch, shankInd, xCoord, yCoord, connected] = ...
        shankMapToGeom_local(meta)
% Copied from generate_lfp_seg_trial.m.

[nchan, ~, ~] = ChannelCountsIM_local(meta);

C = textscan(meta.snsShankMap, '(%d:%d:%d:%d', ...
    'EndOfLine', ')', 'HeaderLines', 1);

shankInd = double(cell2mat(C(1)));
colInd = double(cell2mat(C(2)));
rowInd = double(cell2mat(C(3)));
connected = double(cell2mat(C(4)));

shankInd = shankInd(1:nchan);
colInd = colInd(1:nchan);
rowInd = rowInd(1:nchan);
connected = connected(1:nchan);

geom = getGeomParams_local(meta);

oddRows = logical(mod(rowInd, 2));
evenRows = ~oddRows;

xCoord = colInd * geom.horzPitch;
xCoord(evenRows) = xCoord(evenRows) + geom.even_xOff;
xCoord(oddRows) = xCoord(oddRows) + geom.odd_xOff;
yCoord = rowInd * geom.vertPitch;

nShank = geom.nShank;
shankWidth = geom.shankWidth;
shankPitch = geom.shankPitch;
end


function [AP, LF, SY] = ChannelCountsIM_local(meta)
% Copied from generate_lfp_seg_trial.m.

if isfield(meta, 'snsApLfSy')
    M = str2num(meta.snsApLfSy); %#ok<ST2NM>
elseif isfield(meta, 'acqApLfSy')
    M = str2num(meta.acqApLfSy); %#ok<ST2NM>
else
    error('Meta missing snsApLfSy/acqApLfSy.');
end

AP = M(1);
LF = M(2);
SY = M(3);
end


function geom = getGeomParams_local(meta)
% Copied from generate_lfp_seg_trial.m.

geomTypeMap = makeTypeMap_local();

if isfield(meta, 'imDatPrb_pn')
    pn = meta.imDatPrb_pn;
else
    pn = '3A';
end

if geomTypeMap.isKey(pn)
    geomType = geomTypeMap(pn);
else
    error('Unsupported probe part number: %s', pn);
end

switch geomType
    case 'np1_stag_70um'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 27; geom.odd_xOff = 11;
        geom.horzPitch = 32; geom.vertPitch = 20;
    case 'nhp_lin_70um'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 27; geom.odd_xOff = 27;
        geom.horzPitch = 32; geom.vertPitch = 20;
    case 'nhp_stag_125um_med'
        geom.nShank = 1; geom.shankWidth = 125; geom.shankPitch = 0;
        geom.even_xOff = 27; geom.odd_xOff = 11;
        geom.horzPitch = 87; geom.vertPitch = 20;
    case 'nhp_stag_125um_long'
        geom.nShank = 1; geom.shankWidth = 125; geom.shankPitch = 0;
        geom.even_xOff = 27; geom.odd_xOff = 11;
        geom.horzPitch = 87; geom.vertPitch = 20;
    case 'nhp_lin_125um_med'
        geom.nShank = 1; geom.shankWidth = 125; geom.shankPitch = 0;
        geom.even_xOff = 11; geom.odd_xOff = 11;
        geom.horzPitch = 103; geom.vertPitch = 20;
    case 'nhp_lin_125um_long'
        geom.nShank = 1; geom.shankWidth = 125; geom.shankPitch = 0;
        geom.even_xOff = 11; geom.odd_xOff = 11;
        geom.horzPitch = 103; geom.vertPitch = 20;
    case 'uhd_8col_1bank'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 14; geom.odd_xOff = 14;
        geom.horzPitch = 6; geom.vertPitch = 6;
    case 'uhd_8col_16bank'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 14; geom.odd_xOff = 14;
        geom.horzPitch = 6; geom.vertPitch = 6;
    case 'np2_ss'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 27; geom.odd_xOff = 27;
        geom.horzPitch = 32; geom.vertPitch = 15;
    case 'np2_4s'
        geom.nShank = 4; geom.shankWidth = 70; geom.shankPitch = 250;
        geom.even_xOff = 27; geom.odd_xOff = 27;
        geom.horzPitch = 32; geom.vertPitch = 15;
    case 'NP1120'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 6.75; geom.odd_xOff = 6.75;
        geom.horzPitch = 4.5; geom.vertPitch = 4.5;
    case 'NP1121'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 6.25; geom.odd_xOff = 6.25;
        geom.horzPitch = 3; geom.vertPitch = 3;
    case 'NP1122'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 12.5; geom.odd_xOff = 12.5;
        geom.horzPitch = 3; geom.vertPitch = 3;
    case 'NP1123'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 10.25; geom.odd_xOff = 10.25;
        geom.horzPitch = 4.5; geom.vertPitch = 4.5;
    case 'NP1300'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 11; geom.odd_xOff = 11;
        geom.horzPitch = 48; geom.vertPitch = 20;
    case 'NP1200'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 27; geom.odd_xOff = 11;
        geom.horzPitch = 32; geom.vertPitch = 20;
    case 'NXT3000'
        geom.nShank = 1; geom.shankWidth = 70; geom.shankPitch = 0;
        geom.even_xOff = 53; geom.odd_xOff = 53;
        geom.horzPitch = 0; geom.vertPitch = 15;
    otherwise
        error('Unsupported geometry type: %s', geomType);
end
end


function M = makeTypeMap_local()
% Copied from generate_lfp_seg_trial.m.

M = containers.Map('KeyType', 'char', 'ValueType', 'char');

M('3A') = 'np1_stag_70um';
M('PRB_1_4_0480_1') = 'np1_stag_70um';
M('PRB_1_4_0480_1_C') = 'np1_stag_70um';
M('NP1010') = 'np1_stag_70um';
M('NP1011') = 'np1_stag_70um';
M('NP1012') = 'np1_stag_70um';
M('NP1013') = 'np1_stag_70um';

M('NP1015') = 'nhp_lin_70um';
M('NP1016') = 'nhp_lin_70um';
M('NP1017') = 'nhp_lin_70um';

M('NP1020') = 'nhp_stag_125um_med';
M('NP1021') = 'nhp_stag_125um_med';
M('NP1030') = 'nhp_stag_125um_long';
M('NP1031') = 'nhp_stag_125um_long';

M('NP1022') = 'nhp_lin_125um_med';
M('NP1032') = 'nhp_lin_125um_long';

M('NP1100') = 'uhd_8col_1bank';
M('NP1110') = 'uhd_8col_16bank';

M('PRB2_1_2_0640_0') = 'np2_ss';
M('PRB2_1_4_0480_1') = 'np2_ss';
M('NP2000') = 'np2_ss';
M('NP2003') = 'np2_ss';
M('NP2004') = 'np2_ss';

M('PRB2_4_2_0640_0') = 'np2_4s';
M('PRB2_4_4_0480_1') = 'np2_4s';
M('NP2010') = 'np2_4s';
M('NP2013') = 'np2_4s';
M('NP2014') = 'np2_4s';

M('NP1120') = 'NP1120';
M('NP1121') = 'NP1121';
M('NP1122') = 'NP1122';
M('NP1123') = 'NP1123';
M('NP1300') = 'NP1300';

M('NP1200') = 'NP1200';
M('NXT3000') = 'NXT3000';
end


function rfstimsize = get_single_stimsize(stimsize_trial)
% Copied from RF_analysis.m. One RF run must contain one finite stim size.

finite_sizes = stimsize_trial(isfinite(stimsize_trial));
if isempty(finite_sizes)
    error('No finite stimsize values found for RF run.');
end

unique_sizes = unique(finite_sizes);
if numel(unique_sizes) ~= 1
    error(['RF run has multiple stimulus sizes. Current fit expects one ' ...
        'scalar stimsize. Found %d unique sizes.'], numel(unique_sizes));
end

rfstimsize = unique_sizes(1);
end


function [RFmap, unique_x, unique_y] = compute_rf_map( ...
        response_count_trial, xPos_trial, yPos_trial)
% Copied from RF_analysis.m.
%
% RFmap(site, y, x) = mean response count over trials at the same x/y.
% Any non-position condition dimensions, such as orientation, are collapsed.

[nSite, nTrial] = size(response_count_trial);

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
RFmap = nan(nSite, nYpos, nXpos);

for x = 1:nXpos
    take_x = xPos_trial == unique_x(x);
    for y = 1:nYpos
        take_xy = take_x & yPos_trial == unique_y(y);
        if any(take_xy)
            RFmap(:, y, x) = mean( ...
                response_count_trial(:, take_xy), 2, 'omitnan');
        end
    end
end
end


function results = fitGaussianHeatmaps(data, xc, yc, stimsize)
% Copied from the current RF_analysis.m.
%
% Output:
% results.center  : N x 2 [x0, y0]
% results.size    : N x 2 full 95% RF width [x width, y width]
% results.rsquare : N x 1 R2
% results.params  : N x 6 [amp, x0, y0, sx, sy, offset]
%
% The corrected RF sigma lower bound is stimsize/4, exactly as in the
% current neuron RF analysis.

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

    finite_mask = isfinite(zv_all) & ...
        isfinite(xy_all(:,1)) & isfinite(xy_all(:,2));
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
            [p, ~, ~, flag] = lsqcurvefit( ...
                gauss2d, p0, xy, zv, lb, ub, opts_lsq);
        catch
            p = p0;
            flag = -1;
        end

        if flag <= 0
            warning('Gaussian fit for site index %d did not converge.', k);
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
            warning('Gaussian fminsearch fit for site index %d did not converge.', k);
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
% Copied from RF_analysis.m: objective for the fminsearch fallback.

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
% Copied from RF_analysis.m.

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


function plot_rf_map_depth_desc(site_rf, png_file)
% Depth-sorted all-site RF mosaic. Every tile has the color of its assigned
% depth region; all sites are included regardless of RF R2.

RFmap = site_rf.rfs.map;
site_depth_um = site_rf.site_depth_um(:);
site_ids = site_rf.site_ids(:);
nSite = numel(site_rf.site_ids);

if size(RFmap, 1) ~= nSite
    error('size(site_rf.rfs.map,1) does not match numel(site_rf.site_ids).');
end
required = {'probe_idx', 'site_area_id', 'area_segmentation'};
for k = 1:numel(required)
    if ~isfield(site_rf, required{k})
        error('site_rf.%s is required for the colored all-site RF map.', ...
            required{k});
    end
end
if ~isstruct(site_rf.area_segmentation) || ...
        ~isfield(site_rf.area_segmentation, 'region_names') || ...
        ~isfield(site_rf.area_segmentation, 'region_colors_rgb')
    error(['site_rf.area_segmentation must contain region_names and ' ...
        'region_colors_rgb.']);
end

site_area_id = double(site_rf.site_area_id(:));
region_names = site_rf.area_segmentation.region_names(:);
region_colors_rgb = double( ...
    site_rf.area_segmentation.region_colors_rgb);
n_regions = numel(region_names);

if numel(site_area_id) ~= nSite || n_regions < 1 || ...
        any(~isfinite(site_area_id)) || ...
        any(site_area_id ~= round(site_area_id)) || ...
        any(site_area_id < 1) || any(site_area_id > n_regions)
    error('Every site must have one valid region ID before plotting.');
end
validate_region_colors(region_colors_rgb, n_regions, ...
    'site_rf.area_segmentation.region_colors_rgb');

% Larger depth is placed first. Within one depth, larger 0-based site ID is
% placed first so the smaller/start-side site ID appears later, toward tip 0.
order = get_depth_desc_order(site_depth_um, site_ids);

tile_scale = 5;
border_pix = 3;
gap_pix = 2;
margin_pix = 8;

nCols = ceil(sqrt(nSite * 1.25));
nRows = ceil(nSite / nCols);

[~, nY, nX] = size(RFmap);
inner_h = nY * tile_scale;
inner_w = nX * tile_scale;
tile_h = inner_h + 2 * border_pix;
tile_w = inner_w + 2 * border_pix;

img_h = 2 * margin_pix + nRows * tile_h + (nRows - 1) * gap_pix;
img_w = 2 * margin_pix + nCols * tile_w + (nCols - 1) * gap_pix;

mosaic_rgb = ones(img_h, img_w, 3);
cmap = parula(256);

for ii = 1:nSite
    s = order(ii);
    row = floor((ii - 1) / nCols) + 1;
    col = mod(ii - 1, nCols) + 1;

    y0 = margin_pix + (row - 1) * (tile_h + gap_pix) + 1;
    x0 = margin_pix + (col - 1) * (tile_w + gap_pix) + 1;

    y_outer = y0:(y0 + tile_h - 1);
    x_outer = x0:(x0 + tile_w - 1);

    region_id = site_area_id(s);
    border_color = reshape(region_colors_rgb(region_id,:), [1 1 3]);
    mosaic_rgb(y_outer, x_outer, :) = repmat( ...
        border_color, [numel(y_outer), numel(x_outer), 1]);

    y_inner = (y0 + border_pix):(y0 + border_pix + inner_h - 1);
    x_inner = (x0 + border_pix):(x0 + border_pix + inner_w - 1);

    Z = squeeze(RFmap(s, :, :));
    Z = flipud(Z);

    tile_rgb = rf_tile_to_rgb(Z, cmap, tile_scale);
    mosaic_rgb(y_inner, x_inner, :) = tile_rgb;
end

figure_title = sprintf('All sites | probe %d | n = %d', ...
    site_rf.probe_idx, nSite);
fig = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [80 80 1100 850], 'Name', figure_title, ...
    'NumberTitle', 'off');
ax = axes('Parent', fig, 'Position', [0.04 0.12 0.92 0.80]);
image(ax, mosaic_rgb);
axis(ax, 'image');
axis(ax, 'off');
title(ax, figure_title, 'Interpreter', 'none', 'FontWeight', 'bold');
hold(ax, 'on');

legend_handles = gobjects(n_regions, 1);
legend_labels = cell(n_regions, 1);
for k = 1:n_regions
    legend_handles(k) = plot(ax, NaN, NaN, 's', ...
        'MarkerSize', 10, 'LineStyle', 'none', ...
        'MarkerFaceColor', 'none', ...
        'MarkerEdgeColor', region_colors_rgb(k,:), ...
        'LineWidth', 2.5);
    n_region_sites = sum(site_area_id == k);
    legend_labels{k} = sprintf('%s = %d sites', ...
        region_names{k}, n_region_sites);
end
legend(ax, legend_handles, legend_labels, ...
    'Location', 'southoutside', 'Orientation', 'horizontal', ...
    'Interpreter', 'none', 'Box', 'off');
hold(ax, 'off');

try
    save_figure_png_local(fig, png_file, 200);
catch ME
    close(fig);
    rethrow(ME);
end
close(fig);
end


function save_figure_png_local(fig, png_file, dpi)
drawnow;
try
    if exist('exportgraphics', 'file') == 2
        exportgraphics(fig, png_file, ...
            'Resolution', dpi, 'BackgroundColor', 'white');
    else
        set(fig, 'PaperPositionMode', 'auto');
        print(fig, png_file, '-dpng', sprintf('-r%d', dpi));
    end
catch
    saveas(fig, png_file);
end
end


function tile_rgb = rf_tile_to_rgb(Z, cmap, tile_scale)
% Copied from RF_analysis.m. Each site is scaled independently.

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


function order = get_depth_desc_order(site_depth_um, site_ids)
% Sort recording sites for the 2-D RF mosaic.
%
% Primary key  : depth descending, so depth 0 (probe tip) is last.
% Secondary key: 0-based acquisition site ID descending. Thus, for sites
%                sharing one depth, the smaller/start-side site ID is later.
% NaN depth is placed after all finite depths with the same site-ID rule.

site_depth_um = site_depth_um(:);
site_ids = site_ids(:);
nSite = numel(site_ids);

if numel(site_depth_um) ~= nSite
    error('site_depth_um and site_ids must have the same length.');
end

site_index = (1:nSite)';
finite_depth = isfinite(site_depth_um);
site_id_sort = site_ids;
site_id_sort(~isfinite(site_id_sort)) = -Inf;

finite_idx = site_index(finite_depth);
finite_depth_val = site_depth_um(finite_depth);
finite_site_id = site_id_sort(finite_depth);

if isempty(finite_idx)
    [~, pos] = sortrows([-site_id_sort, site_index], [1 2]);
    order = site_index(pos);
    return;
end

sort_table = [-finite_depth_val, -finite_site_id, finite_idx];
[~, sort_pos] = sortrows(sort_table, [1 2 3]);
finite_order = finite_idx(sort_pos);
nan_order = site_index(~finite_depth);

if ~isempty(nan_order)
    [~, nan_pos] = sortrows( ...
        [-site_id_sort(~finite_depth), nan_order], [1 2]);
    nan_order = nan_order(nan_pos);
end

order = [finite_order; nan_order];
end


function [area_segmentation, site_area_id, site_area_name, final_fig] = ...
        interactively_segment_site_rf_areas(site_rf, r2_threshold, ...
        min_region_depth_um, min_valid_depths_per_region, ...
        center_weight, size_weight, boundary_plane_color)
% Display the two RF views first, then obtain K and interactively confirm
% exactly K continuous depth regions. Return the final boundaries together
% with the user-entered region names and RGB colors.

all_depth = double(site_rf.site_depth_um(:));
finite_depth = all_depth(isfinite(all_depth));
if isempty(finite_depth)
    error('No finite recording-site depths are available for area segmentation.');
end

depth_min = min(finite_depth);
depth_max = max(finite_depth);
features = prepare_area_boundary_features(site_rf, r2_threshold);

preview_title = sprintf([ ...
    'Probe %d: inspect RF pattern, then enter number of regions in Command Window'], ...
    site_rf.probe_idx);
current_fig = plot_site_rf_area_depth_3d( ...
    site_rf, r2_threshold, [], {}, zeros(0,3), ...
    boundary_plane_color, preview_title);
drawnow;

fprintf('\n============================================================\n');
fprintf('Interactive area segmentation for probe %d\n', site_rf.probe_idx);
fprintf('The visible two-panel figure has no boundaries yet.\n');
fprintf('Left: RF centers. Right: 95%% RF ellipses.\n');
fprintf('Both panels use RF R2 >= %.6g.\n', r2_threshold);
fprintf('%d sites at %d unique depths are eligible for boundary estimation.\n', ...
    sum(features.good_site_mask), numel(features.depth_um));
fprintf('============================================================\n');

n_regions = prompt_positive_integer( ...
    'After inspecting the figure, enter the expected number of depth regions: ');

if n_regions == 1
    final_boundaries = zeros(1, 0);
    boundary_is_program_defined = true;
else
    automatic_boundaries = estimate_area_boundaries_dp( ...
        features, depth_min, depth_max, n_regions, ...
        min_region_depth_um, min_valid_depths_per_region, ...
        center_weight, size_weight);

    final_boundaries = automatic_boundaries;
    boundary_is_program_defined = true;
    placeholder_names = make_placeholder_region_names(n_regions);
    placeholder_colors = lines(n_regions);

    if isgraphics(current_fig)
        close(current_fig);
    end
    current_fig = [];

    while true
        if isgraphics(current_fig)
            close(current_fig);
        end

        current_fig = plot_site_rf_area_depth_3d( ...
            site_rf, r2_threshold, final_boundaries, placeholder_names, ...
            placeholder_colors, boundary_plane_color, ...
            sprintf('Probe %d: proposed depth-region boundaries', site_rf.probe_idx));
        drawnow;

        fprintf('\nCurrent boundaries from small to large depth (um):\n  %s\n', ...
            mat2str(final_boundaries, 10));
        fprintf('  1 = Accept the currently displayed boundaries\n');
        fprintf('  2 = Enter manually adjusted boundaries\n');
        fprintf('  3 = Restore the program boundaries and finish adjustment\n');
        choice = prompt_menu_choice('Choose 1, 2, or 3: ', [1 2 3]);

        if choice == 1
            break;
        elseif choice == 2
            final_boundaries = prompt_manual_boundaries( ...
                n_regions, depth_min, depth_max, min_region_depth_um);
            boundary_is_program_defined = false;
        else
            final_boundaries = automatic_boundaries;
            boundary_is_program_defined = true;

            if isgraphics(current_fig)
                close(current_fig);
            end
            current_fig = plot_site_rf_area_depth_3d( ...
                site_rf, r2_threshold, final_boundaries, placeholder_names, ...
                placeholder_colors, boundary_plane_color, ...
                sprintf('Probe %d: restored program boundaries', site_rf.probe_idx));
            drawnow;
            break;
        end
    end
end

region_depth_ranges_um = make_region_depth_ranges( ...
    depth_min, depth_max, final_boundaries);
[region_names, region_colors_rgb] = ...
    prompt_region_names_and_colors(region_depth_ranges_um);

[site_area_id, site_area_name] = assign_sites_to_regions( ...
    all_depth, final_boundaries, region_names);

boundary_evidence = compute_boundary_evidence( ...
    features, final_boundaries, depth_min, depth_max, ...
    center_weight, size_weight);

area_segmentation = struct();
area_segmentation.n_regions = n_regions;
area_segmentation.boundaries_um = final_boundaries(:)';
area_segmentation.boundary_is_program_defined = ...
    logical(boundary_is_program_defined);
area_segmentation.region_names = region_names(:);
area_segmentation.region_colors_rgb = region_colors_rgb;
area_segmentation.region_depth_ranges_um = region_depth_ranges_um;
area_segmentation.site_assignment_rule = ...
    '[lower, upper), final region includes maximum; boundary site goes deeper';
area_segmentation.boundary_evidence = boundary_evidence;
area_segmentation.n_sites_by_region = accumarray( ...
    site_area_id(isfinite(site_area_id)), 1, [n_regions 1], @sum, 0);
area_segmentation.parameters = struct();
area_segmentation.parameters.RF_R2_threshold = r2_threshold;
area_segmentation.parameters.min_region_depth_um = min_region_depth_um;
area_segmentation.parameters.min_valid_depths_per_region = ...
    min_valid_depths_per_region;
area_segmentation.parameters.boundary_center_weight = center_weight;
area_segmentation.parameters.boundary_size_weight = size_weight;
area_segmentation.parameters.boundary_plane_color = boundary_plane_color;
area_segmentation.parameters.boundary_model = ...
    'piecewise linear robust-z [x center, y center, log x size, log y size]';
area_segmentation.parameters.same_depth_summary = 'median';

if isgraphics(current_fig)
    close(current_fig);
end

final_fig = plot_site_rf_area_depth_3d( ...
    site_rf, r2_threshold, final_boundaries, region_names, ...
    region_colors_rgb, boundary_plane_color, ...
    sprintf('Probe %d: final named depth regions', site_rf.probe_idx));
drawnow;

fprintf('\nFinal region assignment for probe %d:\n', site_rf.probe_idx);
for k = 1:n_regions
    fprintf('  Region %d: %.10g to %.10g um -> %s (%d sites)\n', ...
        k, region_depth_ranges_um(k,1), region_depth_ranges_um(k,2), ...
        region_names{k}, area_segmentation.n_sites_by_region(k));
    fprintf('             RGB = [%g %g %g]\n', ...
        region_colors_rgb(k,1), region_colors_rgb(k,2), ...
        region_colors_rgb(k,3));
end
fprintf('Final boundaries were %s.\n', ...
    choose_text(boundary_is_program_defined, ...
    'defined by the program', 'manually adjusted'));
end


function features = prepare_area_boundary_features(site_rf, r2_threshold)
% Aggregate eligible sites at each unique depth and robustly standardize the
% four boundary features. Size is modeled in log space.

r2 = double(site_rf.fit.rsquare(:));
center = double(site_rf.fit.center);
rf_size = double(site_rf.fit.size);
depth = double(site_rf.site_depth_um(:));

good = isfinite(r2) & r2 >= r2_threshold & isfinite(depth) & ...
    all(isfinite(center), 2) & all(isfinite(rf_size), 2) & ...
    all(rf_size > 0, 2);

features = struct();
features.good_site_mask = good;
features.feature_names = {'x_center', 'y_center', 'x_size', 'y_size'};
features.model_feature_names = ...
    {'x_center', 'y_center', 'log_x_size', 'log_y_size'};

if ~any(good)
    features.depth_um = zeros(0, 1);
    features.raw = zeros(0, 4);
    features.model = zeros(0, 4);
    features.model_robust_z = zeros(0, 4);
    features.n_sites_per_depth = zeros(0, 1);
    features.robust_center = nan(1, 4);
    features.robust_scale = nan(1, 4);
    return;
end

[unique_depth, ~, depth_group] = unique(depth(good), 'sorted');
nDepth = numel(unique_depth);
raw = nan(nDepth, 4);
model = nan(nDepth, 4);
n_sites_per_depth = zeros(nDepth, 1);

good_center = center(good, :);
good_size = rf_size(good, :);

for i = 1:nDepth
    take = depth_group == i;
    n_sites_per_depth(i) = sum(take);
    raw(i, 1:2) = median(good_center(take, :), 1);
    raw(i, 3:4) = median(good_size(take, :), 1);
    model(i, 1:2) = raw(i, 1:2);
    model(i, 3:4) = median(log(good_size(take, :)), 1);
end

[model_robust_z, robust_center, robust_scale] = ...
    robust_standardize_columns(model);

features.depth_um = unique_depth(:);
features.raw = raw;
features.model = model;
features.model_robust_z = model_robust_z;
features.n_sites_per_depth = n_sites_per_depth;
features.robust_center = robust_center;
features.robust_scale = robust_scale;
end


function [Z, centers, scales] = robust_standardize_columns(X)
centers = median(X, 1);
scales = 1.4826 * median(abs(X - centers), 1);

for j = 1:size(X, 2)
    if ~isfinite(scales(j)) || scales(j) <= eps(max(1, abs(centers(j))))
        fallback = std(X(:, j), 0, 1);
        if ~isfinite(fallback) || fallback <= eps(max(1, abs(centers(j))))
            fallback = 1;
        end
        scales(j) = fallback;
    end
end

Z = (X - centers) ./ scales;
end


function boundaries = estimate_area_boundaries_dp(features, depth_min, ...
        depth_max, n_regions, min_region_depth_um, min_points, ...
        center_weight, size_weight)
% Find the globally minimum-cost exact K-segment piecewise-linear model.

d = features.depth_um(:);
Z = features.model_robust_z;
nDepth = numel(d);
depth_span = depth_max - depth_min;

if depth_span + boundary_tolerance(depth_min, depth_max) < ...
        n_regions * min_region_depth_um
    error(['Cannot divide the probe into %d regions: the available site ' ...
        'depth span is %.10g um, but at least %.10g um is required by ' ...
        'min_region_depth_um.'], ...
        n_regions, depth_span, n_regions * min_region_depth_um);
end

required_depths = n_regions * min_points;
if nDepth < required_depths
    error(['Cannot divide the probe into %d regions: at least %d eligible ' ...
        'unique depths are required, but only %d pass RF_R2_threshold ' ...
        'with finite center and size fits.'], ...
        n_regions, required_depths, nDepth);
end

[center_cost, size_cost] = precompute_linear_segment_costs(d, Z);
segment_cost = center_weight * center_cost + size_weight * size_cost;

dp = inf(n_regions, nDepth);
previous_end = zeros(n_regions, nDepth);

% First segment. For K>1 its endpoint must leave a boundary and enough
% eligible depths for all remaining segments.
max_first_end = nDepth - (n_regions - 1) * min_points;
for j = min_points:max_first_end
    edge_j = boundary_after_depth_index(d, j, depth_max);
    if edge_j - depth_min + boundary_tolerance(depth_min, depth_max) >= ...
            min_region_depth_um
        dp(1, j) = segment_cost(1, j);
    end
end

for s = 2:n_regions
    min_end = s * min_points;
    if s < n_regions
        max_end = nDepth - (n_regions - s) * min_points;
    else
        max_end = nDepth;
        min_end = nDepth;
    end

    for j = min_end:max_end
        edge_j = boundary_after_depth_index(d, j, depth_max);
        h_min = (s - 1) * min_points;
        h_max = j - min_points;

        for h = h_min:h_max
            if ~isfinite(dp(s-1, h))
                continue;
            end

            edge_h = boundary_after_depth_index(d, h, depth_max);
            if edge_j - edge_h + boundary_tolerance(depth_min, depth_max) < ...
                    min_region_depth_um
                continue;
            end

            candidate = dp(s-1, h) + segment_cost(h+1, j);
            if candidate < dp(s, j)
                dp(s, j) = candidate;
                previous_end(s, j) = h;
            end
        end
    end
end

if ~isfinite(dp(n_regions, nDepth))
    error(['No exact %d-region boundary solution satisfies both ' ...
        'min_region_depth_um=%.10g and ' ...
        'min_valid_depths_per_region=%d for the eligible depth distribution.'], ...
        n_regions, min_region_depth_um, min_points);
end

segment_end = zeros(1, n_regions);
segment_end(n_regions) = nDepth;
for s = n_regions:-1:2
    segment_end(s-1) = previous_end(s, segment_end(s));
end

boundary_after_idx = segment_end(1:end-1);
boundaries = (d(boundary_after_idx) + d(boundary_after_idx + 1)) ./ 2;
boundaries = boundaries(:)';
end


function [center_cost, size_cost] = precompute_linear_segment_costs(depth, Z)
% Fast O(N^2) interval costs for four independent linear regressions.

n = numel(depth);
x_scale = max(max(depth) - min(depth), 1);
x = (depth - mean(depth)) ./ x_scale;

cx = [0; cumsum(x)];
cx2 = [0; cumsum(x.^2)];
cy = [zeros(1, size(Z,2)); cumsum(Z, 1)];
cy2 = [zeros(1, size(Z,2)); cumsum(Z.^2, 1)];
cxy = [zeros(1, size(Z,2)); cumsum(x .* Z, 1)];

center_cost = inf(n, n);
size_cost = inf(n, n);

for i = 1:n
    for j = i:n
        m = j - i + 1;
        sum_x = cx(j+1) - cx(i);
        sum_x2 = cx2(j+1) - cx2(i);
        sum_y = cy(j+1,:) - cy(i,:);
        sum_y2 = cy2(j+1,:) - cy2(i,:);
        sum_xy = cxy(j+1,:) - cxy(i,:);

        sxx = sum_x2 - sum_x^2 / m;
        syy = max(0, sum_y2 - sum_y.^2 / m);
        if sxx > eps(max(1, sum_x2))
            sxy = sum_xy - sum_x .* sum_y / m;
            sse = max(0, syy - (sxy.^2) ./ sxx);
        else
            sse = syy;
        end

        center_cost(i,j) = mean(sse(1:2));
        size_cost(i,j) = mean(sse(3:4));
    end
end
end


function edge = boundary_after_depth_index(depth, idx, depth_max)
if idx < numel(depth)
    edge = (depth(idx) + depth(idx+1)) / 2;
else
    edge = depth_max;
end
end


function tol = boundary_tolerance(depth_min, depth_max)
tol = 100 * eps(max(1, max(abs([depth_min, depth_max]))));
end


function value = prompt_positive_integer(prompt_text)
while true
    try
        value = input(prompt_text);
    catch ME
        fprintf('Invalid input: %s\n', ME.message);
        continue;
    end

    if isnumeric(value) && isscalar(value) && isfinite(value) && ...
            value >= 1 && value == round(value)
        value = double(value);
        return;
    end
    fprintf('Please enter one positive integer, for example 1, 2, or 3.\n');
end
end


function choice = prompt_menu_choice(prompt_text, allowed)
while true
    try
        choice = input(prompt_text);
    catch ME
        fprintf('Invalid input: %s\n', ME.message);
        continue;
    end

    if isnumeric(choice) && isscalar(choice) && isfinite(choice) && ...
            any(choice == allowed)
        choice = double(choice);
        return;
    end
    fprintf('Please enter one of: %s\n', mat2str(allowed));
end
end


function boundaries = prompt_manual_boundaries(n_regions, depth_min, ...
        depth_max, min_region_depth_um)
nBoundary = n_regions - 1;

while true
    fprintf(['Enter exactly %d boundary depths in um, ordered from small ' ...
        'to large depth.\n'], nBoundary);
    fprintf('Example format: [800 1500]\n');

    try
        candidate = input('Manual boundaries (um): ');
    catch ME
        fprintf('Invalid input: %s\n', ME.message);
        continue;
    end

    [ok, message] = validate_manual_boundaries( ...
        candidate, nBoundary, depth_min, depth_max, min_region_depth_um);
    if ok
        boundaries = double(candidate(:)');
        return;
    end
    fprintf('Boundary input rejected: %s\n', message);
end
end


function [ok, message] = validate_manual_boundaries(candidate, nBoundary, ...
        depth_min, depth_max, min_region_depth_um)
ok = false;
message = '';

if ~isnumeric(candidate) || numel(candidate) ~= nBoundary || ...
        any(~isfinite(candidate(:)))
    message = sprintf('enter exactly %d finite numeric values.', nBoundary);
    return;
end

candidate = double(candidate(:)');
if any(diff(candidate) <= 0)
    message = 'boundaries must be strictly increasing.';
    return;
end
if candidate(1) <= depth_min || candidate(end) >= depth_max
    message = sprintf('all boundaries must lie strictly between %.10g and %.10g um.', ...
        depth_min, depth_max);
    return;
end

widths = diff([depth_min, candidate, depth_max]);
if any(widths + boundary_tolerance(depth_min, depth_max) < min_region_depth_um)
    message = sprintf(['every resulting region must be at least %.10g um ' ...
        'wide; proposed widths are %s um.'], ...
        min_region_depth_um, mat2str(widths, 10));
    return;
end

ok = true;
end


function names = make_placeholder_region_names(n_regions)
names = cell(n_regions, 1);
for k = 1:n_regions
    names{k} = sprintf('Region %d', k);
end
end


function ranges = make_region_depth_ranges(depth_min, depth_max, boundaries)
edges = [depth_min, boundaries(:)', depth_max];
ranges = [edges(1:end-1)', edges(2:end)'];
end


function [names, colors_rgb] = prompt_region_names_and_colors(region_ranges)
n_regions = size(region_ranges, 1);
names = cell(n_regions, 1);
colors_rgb = nan(n_regions, 3);

fprintf(['\nAssign region names and RGB colors from SMALL depth ' ...
    '(probe tip) to LARGE depth.\n']);
fprintf('The text NA is allowed as an ordinary region name.\n');
fprintf('Enter each color as [R G B], with every value between 0 and 1.\n');

for k = 1:n_regions
    while true
        prompt_text = sprintf( ...
            'Region %d (%.10g to %.10g um), enter name: ', ...
            k, region_ranges(k,1), region_ranges(k,2));
        value = strtrim(input(prompt_text, 's'));
        if ~isempty(value)
            names{k} = value;
            break;
        end
        fprintf('Region name cannot be empty. Enter NA if appropriate.\n');
    end

    while true
        prompt_text = sprintf( ...
            'Region %d (%s), enter RGB [R G B]: ', k, names{k});
        raw_color = strtrim(input(prompt_text, 's'));
        candidate = str2num(raw_color); %#ok<ST2NM>
        try
            validate_rgb_triplet(candidate, ...
                sprintf('RGB color for region %d (%s)', k, names{k}));
            colors_rgb(k,:) = double(candidate(:)');
            break;
        catch ME
            fprintf('%s\n', ME.message);
        end
    end
end
end


function validate_rgb_triplet(rgb, source_name)
if ~isnumeric(rgb) || numel(rgb) ~= 3 || ...
        any(~isfinite(double(rgb(:)))) || ...
        any(double(rgb(:)) < 0) || any(double(rgb(:)) > 1)
    error('%s must be a finite numeric [R G B] vector in [0,1].', ...
        source_name);
end
end


function validate_region_colors(colors_rgb, n_regions, source_name)
if ~isnumeric(colors_rgb) || ...
        ~isequal(size(colors_rgb), [n_regions, 3]) || ...
        any(~isfinite(double(colors_rgb(:)))) || ...
        any(double(colors_rgb(:)) < 0) || any(double(colors_rgb(:)) > 1)
    error('%s must be an n_regions-by-3 finite RGB matrix in [0,1].', ...
        source_name);
end
end


function site_colors_rgb = assign_site_region_colors( ...
        site_area_id, region_colors_rgb)
site_area_id = double(site_area_id(:));
n_regions = size(region_colors_rgb, 1);
validate_region_colors(region_colors_rgb, n_regions, ...
    'area_segmentation.region_colors_rgb');

site_colors_rgb = nan(numel(site_area_id), 3);
assigned = isfinite(site_area_id);
if any(site_area_id(assigned) ~= round(site_area_id(assigned))) || ...
        any(site_area_id(assigned) < 1) || ...
        any(site_area_id(assigned) > n_regions)
    error('site_area_id contains an invalid assigned region index.');
end
if any(assigned)
    site_colors_rgb(assigned,:) = ...
        region_colors_rgb(site_area_id(assigned),:);
end
end


function [area_id, area_name] = assign_sites_to_regions( ...
        site_depth, boundaries, region_names)
nSite = numel(site_depth);
n_regions = numel(region_names);
area_id = nan(nSite, 1);
area_name = repmat({''}, nSite, 1);

for s = 1:nSite
    if ~isfinite(site_depth(s))
        continue;
    end

    % A site exactly on a boundary belongs to the larger-depth region.
    this_id = 1 + sum(site_depth(s) >= boundaries(:));
    this_id = min(max(this_id, 1), n_regions);
    area_id(s) = this_id;
    area_name{s} = region_names{this_id};
end
end


function evidence = compute_boundary_evidence(features, boundaries, ...
        depth_min, depth_max, center_weight, size_weight)
% Describe each final boundary. Split-gain scores are reductions in linear
% SSE when the two adjacent regions are fitted separately rather than jointly.

nBoundary = numel(boundaries);
template = struct( ...
    'boundary_um', NaN, ...
    'left_region_index', NaN, ...
    'right_region_index', NaN, ...
    'left_depth_range_um', [NaN NaN], ...
    'right_depth_range_um', [NaN NaN], ...
    'n_valid_depths_left', 0, ...
    'n_valid_depths_right', 0, ...
    'feature_names', {features.feature_names}, ...
    'left_median', nan(1,4), ...
    'right_median', nan(1,4), ...
    'median_change_right_minus_left', nan(1,4), ...
    'left_slope_per_um', nan(1,4), ...
    'right_slope_per_um', nan(1,4), ...
    'slope_change_right_minus_left', nan(1,4), ...
    'center_split_gain_unweighted', NaN, ...
    'size_split_gain_unweighted', NaN, ...
    'center_weighted_support', NaN, ...
    'size_weighted_support', NaN, ...
    'combined_support', NaN);
evidence = repmat(template, nBoundary, 1);

if nBoundary == 0
    return;
end

edges = [depth_min, boundaries(:)', depth_max];
d = features.depth_um(:);
raw = features.raw;
Z = features.model_robust_z;

for b = 1:nBoundary
    boundary = boundaries(b);
    left = d >= edges(b) & d < boundary;
    right = d >= boundary & d <= edges(b+2);

    evidence(b).boundary_um = boundary;
    evidence(b).left_region_index = b;
    evidence(b).right_region_index = b + 1;
    evidence(b).left_depth_range_um = [edges(b), boundary];
    evidence(b).right_depth_range_um = [boundary, edges(b+2)];
    evidence(b).n_valid_depths_left = sum(left);
    evidence(b).n_valid_depths_right = sum(right);

    if any(left)
        evidence(b).left_median = median(raw(left,:), 1);
        evidence(b).left_slope_per_um = fit_feature_slopes(d(left), raw(left,:));
    end
    if any(right)
        evidence(b).right_median = median(raw(right,:), 1);
        evidence(b).right_slope_per_um = fit_feature_slopes(d(right), raw(right,:));
    end

    evidence(b).median_change_right_minus_left = ...
        evidence(b).right_median - evidence(b).left_median;
    evidence(b).slope_change_right_minus_left = ...
        evidence(b).right_slope_per_um - evidence(b).left_slope_per_um;

    if any(left) && any(right)
        separate_sse = linear_feature_sse(d(left), Z(left,:)) + ...
            linear_feature_sse(d(right), Z(right,:));
        combined = left | right;
        combined_sse = linear_feature_sse(d(combined), Z(combined,:));
        split_gain = max(0, combined_sse - separate_sse);

        center_gain = mean(split_gain(1:2));
        size_gain = mean(split_gain(3:4));
        evidence(b).center_split_gain_unweighted = center_gain;
        evidence(b).size_split_gain_unweighted = size_gain;
        evidence(b).center_weighted_support = center_weight * center_gain;
        evidence(b).size_weighted_support = size_weight * size_gain;
        evidence(b).combined_support = ...
            evidence(b).center_weighted_support + ...
            evidence(b).size_weighted_support;
    end
end
end


function slopes = fit_feature_slopes(depth, values)
slopes = nan(1, size(values,2));
if numel(depth) < 2 || max(depth) <= min(depth)
    return;
end

x = depth(:) - mean(depth);
denom = sum(x.^2);
if denom <= 0
    return;
end

slopes = (x' * (values - mean(values,1))) ./ denom;
end


function sse = linear_feature_sse(depth, values)
if isempty(depth)
    sse = nan(1, size(values,2));
    return;
end

if numel(depth) == 1 || max(depth) <= min(depth)
    residual = values - mean(values, 1);
else
    x = depth(:) - mean(depth);
    X = [ones(numel(depth),1), x];
    residual = values - X * (X \ values);
end
sse = sum(residual.^2, 1);
end


function fig = plot_site_rf_area_depth_3d(site_rf, r2_threshold, ...
        boundaries, region_names, region_colors_rgb, ...
        boundary_plane_color, figure_title)
% One visible figure with center-only and ellipse panels. During step A,
% boundaries and names are empty. During steps B-D, both panels show the same
% depth-region marks and boundary planes.

n_regions = numel(region_names);
validate_region_colors(region_colors_rgb, n_regions, 'region_colors_rgb');
validate_rgb_triplet(boundary_plane_color, 'boundary_plane_color');
if n_regions > 0 && numel(boundaries) ~= n_regions - 1
    error('Number of boundaries must equal number of regions minus one.');
end

r2 = double(site_rf.fit.rsquare(:));
center = double(site_rf.fit.center);
rf_size = double(site_rf.fit.size);
depth = double(site_rf.site_depth_um(:));

center_good = isfinite(r2) & r2 >= r2_threshold & ...
    all(isfinite(center), 2) & isfinite(depth);
ellipse_good = center_good & all(isfinite(rf_size), 2) & all(rf_size > 0, 2);

color_values = r2(center_good | ellipse_good);
if isempty(color_values)
    color_limits = [r2_threshold, r2_threshold + 1];
else
    color_limits = get_color_limits(color_values);
end
cmap = parula(256);

fig = figure('Visible', 'on', 'Color', 'w', ...
    'Position', [40 80 1500 760], 'Name', figure_title, ...
    'NumberTitle', 'off');
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');

ax1 = nexttile(layout, 1);
plot_center_panel(ax1, center, depth, r2, center_good, ...
    r2_threshold, cmap, color_limits);
decorate_area_depth_ranges(ax1, depth, boundaries, region_names, ...
    region_colors_rgb, boundary_plane_color);

ax2 = nexttile(layout, 2);
plot_ellipse_panel(ax2, center, rf_size, depth, r2, ellipse_good, ...
    r2_threshold, cmap, color_limits);
decorate_area_depth_ranges(ax2, depth, boundaries, region_names, ...
    region_colors_rgb, boundary_plane_color);

title(layout, figure_title, 'Interpreter', 'none', 'FontWeight', 'bold');
end


function plot_center_panel(ax, center, depth, r2, good, ...
        r2_threshold, cmap, color_limits)
if ~any(good)
    plot_empty_rf_3d_axes(ax, r2_threshold, 'center');
    return;
end

scatter3(ax, center(good,1), center(good,2), depth(good), ...
    42, r2(good), 'filled', 'MarkerEdgeColor', [0.15 0.15 0.15]);
colormap(ax, cmap);
caxis(ax, color_limits);
cb = colorbar(ax);
cb.Label.String = 'Gaussian fit R^2';
xlabel(ax, 'RF x center');
ylabel(ax, 'RF y center');
zlabel(ax, 'Depth from probe tip (um)');
title(ax, sprintf('RF centers, R^2 >= %.3g (n=%d)', ...
    r2_threshold, sum(good)));
grid(ax, 'on');
box(ax, 'on');
axis(ax, 'tight');
view(ax, 42, 25);
end


function plot_ellipse_panel(ax, center, rf_size, depth, r2, good, ...
        r2_threshold, cmap, color_limits)
if ~any(good)
    plot_empty_rf_3d_axes(ax, r2_threshold, 'center/size');
    return;
end

hold(ax, 'on');
theta = linspace(0, 2*pi, 121);
good_idx = find(good);

for ii = 1:numel(good_idx)
    s = good_idx(ii);
    xe = center(s,1) + rf_size(s,1) / 2 * cos(theta);
    ye = center(s,2) + rf_size(s,2) / 2 * sin(theta);
    ze = depth(s) * ones(size(theta));
    this_color = value_to_colormap(r2(s), color_limits, cmap);
    plot3(ax, xe, ye, ze, '-', 'Color', this_color, 'LineWidth', 1.1);
end

scatter3(ax, center(good,1), center(good,2), depth(good), ...
    20, r2(good), 'filled', 'MarkerEdgeColor', [0.15 0.15 0.15]);
colormap(ax, cmap);
caxis(ax, color_limits);
cb = colorbar(ax);
cb.Label.String = 'Gaussian fit R^2';
xlabel(ax, 'RF x');
ylabel(ax, 'RF y');
zlabel(ax, 'Depth from probe tip (um)');
title(ax, sprintf('95%% RF ellipses, R^2 >= %.3g (n=%d)', ...
    r2_threshold, sum(good)));
grid(ax, 'on');
box(ax, 'on');
axis(ax, 'tight');
view(ax, 42, 25);
hold(ax, 'off');
end


function decorate_area_depth_ranges(ax, all_depth, boundaries, region_names, ...
        region_colors_rgb, boundary_plane_color)
finite_depth = all_depth(isfinite(all_depth));
if isempty(finite_depth) || strcmp(ax.Visible, 'off')
    return;
end

depth_min = min(finite_depth);
depth_max = max(finite_depth);
if depth_max > depth_min
    zlim(ax, [depth_min depth_max]);
else
    zlim(ax, [depth_min-1 depth_max+1]);
end

ensure_nonzero_xy_limits(ax);
set_rf_depth_aspect(ax);

if isempty(region_names)
    return;
end

xl = xlim(ax);
yl = ylim(ax);
edges = [depth_min, boundaries(:)', depth_max];
n_regions = numel(region_names);
validate_region_colors(region_colors_rgb, n_regions, 'region_colors_rgb');
validate_rgb_triplet(boundary_plane_color, 'boundary_plane_color');

hold_state = ishold(ax);
hold(ax, 'on');

for k = 1:n_regions
    z0 = edges(k);
    z1 = edges(k+1);
    color = region_colors_rgb(k,:);

    plot3(ax, [xl(2) xl(2)], [yl(2) yl(2)], [z0 z1], '-', ...
        'Color', color, 'LineWidth', 7);
    text(ax, xl(2), yl(2), (z0+z1)/2, ...
        sprintf('  %s\n  %.4g-%.4g um', region_names{k}, z0, z1), ...
        'Color', color, 'FontWeight', 'bold', 'FontSize', 9, ...
        'VerticalAlignment', 'middle', 'Interpreter', 'none');
end

for b = 1:numel(boundaries)
    z = boundaries(b);
    plane_color = boundary_plane_color;
    X = [xl(1) xl(2); xl(1) xl(2)];
    Y = [yl(1) yl(1); yl(2) yl(2)];
    Z = z * ones(2,2);
    surf(ax, X, Y, Z, 'FaceColor', plane_color, 'FaceAlpha', 0.13, ...
        'EdgeColor', [0.15 0.15 0.15], 'LineStyle', '--');
    text(ax, xl(1), yl(1), z, sprintf('  boundary %d = %.6g um', b, z), ...
        'Color', [0.1 0.1 0.1], 'FontWeight', 'bold', ...
        'VerticalAlignment', 'bottom');
end

if ~hold_state
    hold(ax, 'off');
end
end


function ensure_nonzero_xy_limits(ax)
xl = xlim(ax);
yl = ylim(ax);

if diff(xl) <= 0 || ~all(isfinite(xl))
    xl = [-1 1];
elseif diff(xl) < eps(max(1, max(abs(xl))))
    xl = xl + [-1 1];
end
if diff(yl) <= 0 || ~all(isfinite(yl))
    yl = [-1 1];
elseif diff(yl) < eps(max(1, max(abs(yl))))
    yl = yl + [-1 1];
end

xlim(ax, xl);
ylim(ax, yl);
end


function plot_empty_rf_3d_axes(ax, r2_threshold, required_fit)
axis(ax, 'off');
text(ax, 0.5, 0.5, 0.5, ...
    sprintf(['No finite recording-site %s fits pass R^2 >= %.3g'], ...
    required_fit, r2_threshold), ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', ...
    'FontSize', 12);
end


function out = choose_text(condition, true_text, false_text)
if condition
    out = true_text;
else
    out = false_text;
end
end


function set_rf_depth_aspect(ax)
% Keep identical visual scale for RF x and y while compressing the much
% larger depth range enough to keep the 3-D plot readable.

xl = xlim(ax);
yl = ylim(ax);
zl = zlim(ax);

xy_span = max([diff(xl), diff(yl)]);

if isfinite(xy_span) && xy_span > 0 && ...
        all(isfinite([diff(xl), diff(yl), diff(zl)]))
    % Plot-box x/y sizes follow their data spans, preserving circular and
    % elliptical RF shape in the visual-field plane. Z is displayed as a
    % moderately taller third dimension rather than at its much larger um
    % numeric scale.
    pbaspect(ax, [max(diff(xl), eps), max(diff(yl), eps), 1.25*xy_span]);
else
    pbaspect(ax, [1, 1, 1]);
end
end


function limits = get_color_limits(values)
values = values(isfinite(values));
lo = min(values);
hi = max(values);

if hi > lo
    limits = [lo, hi];
else
    delta = max(1e-6, max(1, abs(lo)) * 0.01);
    limits = [lo-delta, hi+delta];
end
end


function color = value_to_colormap(value, limits, cmap)
fraction = (value - limits(1)) / (limits(2) - limits(1));
fraction = min(max(fraction, 0), 1);
idx = round(fraction * (size(cmap,1)-1)) + 1;
color = cmap(idx, :);
end
