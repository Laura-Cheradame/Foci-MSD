%% ============================================================
%  Ensemble_Nucleoli_MSD_genotype_raw_vs_exclusion.m
%  ------------------------------------------------------------
%  Purpose : Ensemble MSD per cell-cycle class for nucleoli, as a
%            reference/control structure for comparison against
%            foci MSD (Ensemble_MSD_genotype_raw_vs_exclusion.m).
%            Same analysis, same exclusion list
%            (excluded_nuclei_MSD.csv, residual rotation) - only
%            the input CSV and output labels differ from the foci
%            version.
%  Input   : nucleoli_tracks.csv produced by 08n_track_nucleoli.py
%              columns: nucleus_id, cell_class, track_id, frame,
%                       x_px, y_px, area_px2, mean_int_raw,
%                       total_int_raw, mean_prob
%            excluded_nuclei_MSD.csv (optional, same folder as
%              nucleoli_tracks.csv) - list of nucleus_id to
%              exclude from MSD analysis only (residual
%              registration rotation artifacts)
%  Output  : MSD figure (with vs without exclusion) + console
%            report of D and alpha per class, for both conditions
%  Next    : 09n_Nucleoli_Tracks_properties.Rmd
%  Run in  : MATLAB
% =============================================================
clear; clc; close all;

%% ---------------- PATH CONFIG ----------------
% No hardcoded paths: select nucleoli_tracks.csv interactively.
% excluded_nuclei_MSD.csv is looked up next to it, if present.
[csvFile, csvDir] = uigetfile('*.csv', 'Select nucleoli_tracks.csv');
if isequal(csvFile, 0); return; end
tracksPath = fullfile(csvDir, csvFile);

%% ---------------- PARAMETERS ----------------
dt        = 300;      % frame interval in seconds
pixelSize = 0.1816;   % µm per pixel - applied at read time
minLength = 20;       % minimum track length (frames)
minTracks = 2;        % hide MSD points where fewer than N tracks contribute

% Four groups: genotype x cell-cycle class
conditions(1) = struct('label', 'WT_G1',   'genotype', 'WT', 'class', 'G1',   'color', [0.9216 0.6627 0.6863], 'marker', '^');
conditions(2) = struct('label', 'WT_S_G2', 'genotype', 'WT', 'class', 'S_G2', 'color', [0.8549 0.4471 0.4941], 'marker', 'd');
conditions(3) = struct('label', 'KO_G1',   'genotype', 'KO', 'class', 'G1',   'color', [0.6039 0.5647 0.6510], 'marker', 'o');
conditions(4) = struct('label', 'KO_S_G2', 'genotype', 'KO', 'class', 'S_G2', 'color', [0.4118 0.3608 0.4745], 'marker', 's');

%% ---------------- READ AND VALIDATE CSV ----------------
fprintf('Reading: %s\n', tracksPath);
T = readtable(tracksPath, 'TextType', 'string');

required = {'nucleus_id','cell_class','track_id','frame','x_px','y_px'};
missing  = required(~ismember(required, T.Properties.VariableNames));
if ~isempty(missing)
    error('Missing columns in CSV: %s', strjoin(missing, ', '));
end

T.x_um = T.x_px * pixelSize;
T.y_um = T.y_px * pixelSize;

parts = cellfun(@(s) strsplit(s, '_'), cellstr(T.nucleus_id), 'UniformOutput', false);
T.genotype = string(cellfun(@(p) p{2}, parts, 'UniformOutput', false));

T.global_track_id = T.nucleus_id + "_" + string(T.track_id);

fprintf('Loaded %d spots, %d unique tracks, %d nuclei\n', ...
    height(T), numel(unique(T.global_track_id)), numel(unique(T.nucleus_id)));

T_all = T;   % unfiltered copy for the "no exclusion" comparison arm

%% ---------------- EXCLUDE FLAGGED NUCLEI (RESIDUAL ROTATION) ----------------
% SAME exclusion file as the foci MSD script - residual rotation is a
% property of the nucleus/registration, not of which structure (foci vs
% nucleoli) is being tracked within it, so the flagged nucleus list
% carries over unchanged.
exclusionFile = fullfile(csvDir, 'excluded_nuclei_MSD.csv');

if isfile(exclusionFile)
    raw = fileread(exclusionFile);
    tokens = string(strsplit(strtrim(raw)));
    tokens = tokens(tokens ~= "");

    if tokens(1) == "nucleus_id"
        tokens = tokens(2:end);
    end

    excl = table(tokens(:), 'VariableNames', {'nucleus_id'});

    allIds    = unique(T_all.nucleus_id);
    matched   = excl.nucleus_id(ismember(excl.nucleus_id, allIds));
    unmatched = excl.nucleus_id(~ismember(excl.nucleus_id, allIds));

    fprintf('\nExclusion list check:\n');
    fprintf('  %d of %d ID(s) matched a nucleus in the data.\n', ...
        numel(matched), numel(excl.nucleus_id));

    if ~isempty(unmatched)
        fprintf('  WARNING - %d ID(s) in exclusion file not found (check for typos):\n', ...
            numel(unmatched));
        for i = 1:numel(unmatched)
            fprintf('    "%s"\n', unmatched(i));
        end
    end

    nBefore = numel(unique(T.nucleus_id));
    T = T(~ismember(T.nucleus_id, excl.nucleus_id), :);
    nAfter = numel(unique(T.nucleus_id));

    fprintf('\nExcluded %d nuclei (residual rotation) from MSD analysis.\n', ...
        nBefore - nAfter);

    fprintf('Excluded nuclei by condition:\n');
    exclRows = T_all(ismember(T_all.nucleus_id, excl.nucleus_id), :);
    for c = 1:numel(conditions)
        n = numel(unique(exclRows.nucleus_id( ...
            exclRows.genotype == conditions(c).genotype & ...
            exclRows.cell_class == conditions(c).class)));
        fprintf('  %s: %d\n', conditions(c).label, n);
    end
else
    warning('No exclusion file found at %s - running with all nuclei.', exclusionFile);
end

%% ---------------- SANITY CHECK ----------------
fprintf('\n=== Group breakdown (post-exclusion) ===\n');
for c = 1:numel(conditions)
    sub = T(T.genotype == conditions(c).genotype & T.cell_class == conditions(c).class, :);
    fprintf('  %s: %d spots, %d tracks, %d nuclei\n', ...
        conditions(c).label, height(sub), ...
        numel(unique(sub.global_track_id)), ...
        numel(unique(sub.nucleus_id)));
end

%% ---------------- FIT SETTINGS ----------------
ft   = fittype('4*D*(x^alpha)', 'independent', 'x', 'coefficients', {'D','alpha'});
opts = fitoptions(ft);
opts.StartPoint = [0.005, 1];
opts.Lower      = [0,     0];
opts.Upper      = [Inf,   2];

%% ---------------- COMPUTE ENSEMBLE MSD: WITH vs WITHOUT EXCLUSION ----------------
fprintf('\n=== Fit results ===\n');
conditions_all  = runEnsembleAndFit(T_all, conditions, dt, minLength, minTracks, ft, opts, 'All nuclei');
conditions_excl = runEnsembleAndFit(T,     conditions, dt, minLength, minTracks, ft, opts, 'Excluded flagged nuclei');

%% ---------------- COMPARISON TABLE: WITH vs WITHOUT EXCLUSION ----------------
fprintf('\n=== D, alpha, R²: with vs without exclusion ===\n');
fprintf('%-10s %10s %10s %10s | %10s %10s %10s\n', ...
    'Group', 'D_all', 'alpha_all', 'R2_all', 'D_excl', 'alpha_excl', 'R2_excl');
for c = 1:numel(conditions)
    fprintf('%-10s %10.5f %10.3f %10.3f | %10.5f %10.3f %10.3f\n', ...
        conditions(c).label, ...
        conditions_all(c).D,  conditions_all(c).alpha,  conditions_all(c).R2, ...
        conditions_excl(c).D, conditions_excl(c).alpha, conditions_excl(c).R2);
end

%% ---------------- PLOT: SIDE-BY-SIDE COMPARISON ----------------
nCond      = numel(conditions);
annoLineH  = 0.035;
annoFrac   = annoLineH * nCond + 0.05;   % vertical fraction reserved for annotation text

fig = figure('Units','normalized','Position',[0.05 0.1 0.9 0.75]);

plotTitles = {'All nuclei (no exclusion)', 'Excluded flagged nuclei'};
condSets   = {conditions_all, conditions_excl};
alpha_sym  = char(945);

axWidth  = 0.40;
axHeight = 0.82 - annoFrac;
axBottom = annoFrac + 0.08;
axLefts  = [0.06, 0.56];

for panelIdx = 1:2
    ax = axes('Units','normalized', 'Position',[axLefts(panelIdx), axBottom, axWidth, axHeight]);
    hold(ax, 'on');
    condsCur = condSets{panelIdx};
    legendLabels = {};
    anno_lines   = {};

    for c = 1:numel(condsCur)
        if isempty(condsCur(c).tau); continue; end
        h = errorbar(ax, condsCur(c).tau / 60, condsCur(c).mean, condsCur(c).sem, ...
            [condsCur(c).marker, '-'], ...
            'LineWidth', 1.5, ...
            'Color',     condsCur(c).color);
        h.UserData = condsCur(c).label;
        legendLabels{end+1} = condsCur(c).label;

        anno_lines{end+1} = sprintf('%s:  nuclei=%d, tracks=%d,  D=%.5f µm²/s,  %s=%.3f,  R²=%.3f', ...
            condsCur(c).label, condsCur(c).nNuclei, condsCur(c).nTracks, ...
            condsCur(c).D, alpha_sym, condsCur(c).alpha, condsCur(c).R2);
    end

    xlabel(ax, 'Lag time (min)');
    ylabel(ax, 'MSD (µm²)');
    title(ax, plotTitles{panelIdx});
    legend(ax, legendLabels, 'Location','northwest', 'Interpreter','none', 'FontSize', 7);
    grid(ax, 'on');

    anno_str = strjoin(anno_lines, newline);
    annotation(fig, 'textbox', ...
        [axLefts(panelIdx), 0.01, axWidth, annoFrac + 0.03], ...
        'String',              anno_str, ...
        'Units',               'normalized', ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment',   'middle', ...
        'FontSize',            7.5, ...
        'BackgroundColor',     [0.97 0.97 0.97], ...
        'EdgeColor',           [0.6 0.6 0.6], ...
        'Interpreter',         'none', ...
        'FitBoxToText',        false, ...
        'LineStyle',           '-');
end

sgtitle(fig, 'Nucleoli ensemble MSD \pm SEM — with vs without exclusion', 'Interpreter','tex', 'FontSize', 14);

dcm = datacursormode(fig);
set(dcm, 'UpdateFcn', @(~,event) ensembleCursorTip(event));

defaultName = 'MSD_ensemble_comparison_nucleoli_exclusion';
figName = inputdlg('Enter figure filename (without extension):', ...
    'Save Figure', 1, {defaultName});
if ~isempty(figName)
    print(fig, fullfile(csvDir, figName{1}), '-dsvg');
    fprintf('Figure saved: %s.svg\n', figName{1});
end

%% ================================================================
%  LOCAL FUNCTIONS
%% ================================================================

function condsOut = runEnsembleAndFit(Tdata, conditionsTemplate, dt, minLength, minTracks, ft, opts, tag)
    condsOut = conditionsTemplate;

    for c = 1:numel(condsOut)
        mask = Tdata.genotype == condsOut(c).genotype & Tdata.cell_class == condsOut(c).class;
        if ~any(mask)
            warning('[%s] %s: no data found - skipping.', tag, condsOut(c).label);
            condsOut(c).tau = []; condsOut(c).mean = []; condsOut(c).sem = [];
            condsOut(c).nTracks = 0; condsOut(c).nNuclei = 0;
            condsOut(c).D = NaN; condsOut(c).alpha = NaN; condsOut(c).R2 = NaN;
            continue
        end

        subT = Tdata(mask, :);
        [condsOut(c).tau, condsOut(c).mean, condsOut(c).sem, ...
         condsOut(c).nTracks, condsOut(c).nNuclei] = computeEnsemble(subT, dt, minLength, minTracks);

        if isempty(condsOut(c).tau)
            condsOut(c).D = NaN; condsOut(c).alpha = NaN; condsOut(c).R2 = NaN;
            continue
        end

        [f_, gof_] = fit(condsOut(c).tau, condsOut(c).mean, ft, opts);
        condsOut(c).D     = f_.D;
        condsOut(c).alpha = f_.alpha;
        condsOut(c).R2    = gof_.rsquare;

        fprintf('  [%s] %s: D = %.5f µm²/s,  alpha = %.3f,  R² = %.3f,  nuclei = %d,  tracks = %d\n', ...
            tag, condsOut(c).label, f_.D, f_.alpha, gof_.rsquare, ...
            condsOut(c).nNuclei, condsOut(c).nTracks);
    end
end

function [tau_sec, meanMSD, semMSD, nTracks, nNuclei] = ...
        computeEnsemble(subT, dt, minLength, minTracks)
    trackIDs = unique(subT.global_track_id);
    nNuclei  = numel(unique(subT.nucleus_id));
    trajectories = {};
    trackCounter = 0;

    for k = 1:numel(trackIDs)
        traj = subT(subT.global_track_id == trackIDs(k), :);
        traj = sortrows(traj, 'frame');
        [~, uniqueIdx] = unique(traj.frame, 'first');
        traj = traj(uniqueIdx, :);
        if height(traj) < minLength; continue; end
        trackCounter = trackCounter + 1;
        trajectories{trackCounter} = traj;
    end

    if isempty(trajectories)
        tau_sec = []; meanMSD = []; semMSD = []; nTracks = 0; nNuclei = 0;
        warning('No valid trajectories found.');
        return
    end

    nTracks = numel(trajectories);
    maxLag  = max(cellfun(@height, trajectories)) - 1;
    allMSD  = NaN(maxLag, nTracks);

    for k = 1:nTracks
        traj   = trajectories{k};
        X      = traj.x_um;
        Y      = traj.y_um;
        N      = numel(X);
        frames = traj.frame;

        for tau = 1:(N-1)
            frameDiff = frames(1+tau:end) - frames(1:end-tau);
            matchIdx  = frameDiff == tau;
            dx = X(1+tau:end) - X(1:end-tau);
            dy = Y(1+tau:end) - Y(1:end-tau);
            if any(matchIdx)
                allMSD(tau, k) = mean(dx(matchIdx).^2 + dy(matchIdx).^2);
            end
        end
    end

    meanMSD  = mean(allMSD, 2, 'omitnan');
    stdMSD   = std(allMSD,  0, 2, 'omitnan');
    nPerLag  = sum(~isnan(allMSD), 2);
    semMSD   = stdMSD ./ sqrt(nPerLag);
    tau_sec  = (1:maxLag)' * dt;

    valid   = nPerLag >= minTracks;
    meanMSD = meanMSD(valid);
    semMSD  = semMSD(valid);
    tau_sec = tau_sec(valid);
end

function txt = ensembleCursorTip(event)
    pos   = event.Position;
    label = event.Target.UserData;
    if isempty(label); label = '?'; end
    txt = {sprintf('Class: %s',       label), ...
           sprintf('Lag: %.1f min',   pos(1)), ...
           sprintf('MSD: %.4f µm²',   pos(2))};
end
