%% loading in LSL file and preprocessing the data
clc; clear all; close all;
% set relevant paths %
gitPath = 'C:\Users\yoelgo\Documents\GitHub\'; % path of the local GitHub
cd([gitPath 'MP_analyses\MirrorPods_ExpAnalysis\']); % path of this specific project in Github
addpath([gitPath 'MP_analyses\extra_functions\']); % add the function in the "extra_functions" folder in the github project
env = setupEnviroment11(); % a custom function which sets all the paths and prepares the variable enviroment (env) for this experiment
clear gitPath

%%
n = 'd66';   % participant ID
nidx = find(contains({env.data.cleanFiles.name}, [n '_EEG']));
dat1 = load(fullfile(env.data.cleanFiles(nidx(1)).folder,...
    env.data.cleanFiles(nidx(1)).name), 'dat_after_ICA').dat_after_ICA;
ID1 = extractBefore(env.data.cleanFiles(nidx(1)).name, '_EEG');

dat2 = load(fullfile(env.data.cleanFiles(nidx(2)).folder,...
    env.data.cleanFiles(nidx(2)).name), 'dat_after_ICA').dat_after_ICA;
ID2 = extractBefore(env.data.cleanFiles(nidx(2)).name, '_EEG');
env.ID1 = ID1;
env.ID2 = ID2;

% fix trialtable
cfg = [];
cfg.ID = ID1;
cfg.trlTable = dat1.trialinfo;
dat1.trialinfo = fixMarkers(cfg);

cfg = [];
cfg.ID = ID2;
cfg.trlTable = dat2.trialinfo;
dat2.trialinfo = fixMarkers(cfg);

%% --- settings ---
trls = [9:16 19]
for i=1:length(trls)
    plotMode   = 'dyad';                    % 'dyad' = plot both participants | 'single' = plot one
    singleIdx  = 2;                         % used only in 'single' mode: 1 = dat1, 2 = dat2
    trlRow     = trls(i);                         % row of trialinfo to analyse
    winLen     = 10;                        % window length (s)
    overlapPct = 90;                        % window overlap (%)
    channels   = {'Cz'};
    Hz         = 40;                        % frequency for the time course
    xfreq      = [0.5 5];                   % FFT x-axis range
    SNR        = 'yes';                     % 'yes' = Hz / mean(Hz-SNRrange & Hz+SNRrange) | 'no' = raw power
    SNRrange   = 1;                         % distance (Hz) of the neighbouring bins
    colors     = {[1.00 0.55 0.10], ...     % orange      -> dat1
        [0.45 0.75 1.00]};        % light blue  -> dat2
    chStr      = strjoin(channels, ', ');

    allDat    = {dat1, dat2};
    allID     = {ID1, ID2};
    allLabels = {sprintf('%s EEG1', ID1), sprintf('%s EEG2', ID2)};

    % choose who to plot
    switch lower(plotMode)
        case 'dyad'
            pIdx = [1 2];
        case 'single'
            pIdx = singleIdx;
        otherwise
            error('plotMode must be ''dyad'' or ''single''.');
    end

    % condition check
    condType = string(allDat{pIdx(1)}.trialinfo{trlRow,1});
    cond     = strjoin(string(allDat{pIdx(1)}.trialinfo{trlRow,1:2}), " ");
    if strcmpi(plotMode, 'dyad') && contains(condType, "solo", 'IgnoreCase', true)
        error('condition had only single participation');
    end

    % analyse each selected participant
    res = cell(1, numel(pIdx));
    for k = 1:numel(pIdx)
        res{k} = analyseTrial(allDat{pIdx(k)}, allLabels{pIdx(k)}, trlRow, winLen, ...
            overlapPct, channels, Hz, SNR, SNRrange, xfreq);
    end
    IDs    = allID(pIdx);
    labels = allLabels(pIdx);
    disp(res{1}.f(1:5))
    %
    % ===================== figure =====================
    figure('Color','w','Position',[100 100 1400 550]);
    tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    title(tl, sprintf('ID = %s  |  trial %d  |  %s condition  |  channels: %s', ...
        strjoin(unique(IDs, 'stable'), ' & '), trlRow, cond, chStr), ...
        'FontSize', 16, 'FontWeight','bold', 'Interpreter','none');

    axL = nexttile; hold(axL,'on');
    axR = nexttile; hold(axR,'on');
    hL = gobjects(1, numel(pIdx));
    nWinStr = strings(1, numel(pIdx));
    for k = 1:numel(pIdx)
        c = colors{pIdx(k)};
        r = res{k};
        % --- left: average FFT over windows
        hL(k) = plotMeanSEM(axL, r.f, r.P, c);
        % --- right: 40 Hz value (power or SNR) of each window over time
        plot(axR, r.tWin, r.p40, 'Color', c, 'LineWidth', 1.2);
        nWinStr(k) = sprintf('%s: %d', labels{k}, r.nKeep);
    end

    % --- left axis
    xline(axL, Hz, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
    xline(axL, 112/60, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
    xline(axL, 129/60, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
    xlim(axL, xfreq);
    xlabel(axL, 'Frequency (Hz)'); ylabel(axL, 'Power (\muV^2)');
    title(axL, sprintf('FFT (windows averaged - %s)', strjoin(nWinStr, ', ')), ...
        'FontSize', 14, 'Interpreter', 'none');
    legend(axL, hL, labels, 'Interpreter', 'none', 'Location', 'best', 'Box', 'off');

    % --- right axis
    xlabel(axR, 'Time (s)');
    if strcmpi(SNR, 'yes')
        ylabel(axR, sprintf('SNR: %g Hz / mean(%g & %g Hz)', Hz, Hz-SNRrange, Hz+SNRrange));
        title(axR, sprintf('%g Hz SNR per %g s window (%g%% overlap)', Hz, winLen, overlapPct), 'FontSize', 14);
        yline(axR, 1, ':k', 'HandleVisibility', 'off');            % SNR = 1 -> no peak
    else
        ylabel(axR, sprintf('Power at %g Hz (\\muV^2)', Hz));
        title(axR, sprintf('%g Hz power per %g s window (%g%% overlap)', Hz, winLen, overlapPct), 'FontSize', 14);
end

set([axL axR], 'FontSize', 12, 'LineWidth', 1, 'TickDir','out', 'Box','off');
if strcmpi(SNR, 'no')                                          % same units -> share y axis
    linkaxes([axL axR], 'y');
    e = floor(log10(max([axL.YLim(2) axR.YLim(2)])));
    axL.YAxis.Exponent = e;
    axR.YAxis.Exponent = e;
end

% --- save
condTag = regexprep(char(cond), '[^\w-]', '_');               % make condition safe for a file name
fname = sprintf('nonlinked_%s_%s_trl%d_%gsecWindow_FFT_%gHz_SNR-%s_%s.jpg', ...
                strjoin(unique(IDs, 'stable'), '_'), plotMode, trlRow, winLen, Hz, SNR, condTag);
%saveas(gcf, fullfile("C:\Users\yoelgo\Documents\GitHub\MP_analyses\MirrorPods_ExpAnalysis\FreqTagging_Figures\", fname));
end

%%
%% --- scalp topography ---
SNR = 'yes';                                % 'yes' = SNR | 'no' = raw power at Hz
ttl = 'power'; if strcmpi(SNR, 'yes'), ttl = 'SNR'; end
for i = 1:length(trls)
    trlRow = trls(i);
    cond   = strjoin(string(allDat{pIdx(1)}.trialinfo{trlRow,1:2}), " ");
    F      = cell(1, numel(pIdx));
    for k = 1:numel(pIdx)
        cfg = [];
        cfg.trials  = trlRow;
        cfg.channel = {'all', '-EoG'};
        D = ft_selectdata(cfg, allDat{pIdx(k)});

        cfg = [];
        cfg.length  = winLen;
        cfg.overlap = overlapPct/100;
        D = ft_redefinetrial(cfg, D);

        cfg = [];
        cfg.trials = find(cellfun(@(x) ~any(isnan(x(:))), D.trial));   % drop windows with NaNs
        D = ft_selectdata(cfg, D);

        cfg = [];
        cfg.method = 'mtmfft';
        cfg.output = 'pow';
        cfg.taper  = 'hanning';
        cfg.pad    = 'nextpow2';
        cfg.foilim = Hz + [-SNRrange-1, SNRrange+1];
        F{k} = ft_freqanalysis(cfg, D);

        if strcmpi(SNR, 'yes')
            [~, fn] = min(abs(F{k}.freq(:) - (Hz + [-SNRrange SNRrange])));
            F{k}.powspctrm = F{k}.powspctrm ./ mean(F{k}.powspctrm(:, fn), 2);
        end
    end

    [~, fi] = min(abs(F{1}.freq - Hz));
    v = cell2mat(cellfun(@(f) f.powspctrm(:, fi), F, 'UniformOutput', false));
    figure('Color','w','Position',[100 100 500*numel(pIdx) 450]);
    for k = 1:numel(pIdx)
        subplot(1, numel(pIdx), k);
        cfg = [];
        cfg.layout    = env.EEG.lay;
        cfg.parameter = 'powspctrm';
        cfg.xlim      = [Hz Hz];
        cfg.zlim      = [min(v(:)) max(v(:))];      % same colour scale for both participants
        cfg.marker    = 'on';
        cfg.comment   = 'no';
        cfg.colorbar  = 'yes';
        cfg.figure    = 'gca';
        ft_topoplotER(cfg, F{k});
        title(allLabels{pIdx(k)}, 'Interpreter', 'none');
    end
    sgtitle(sprintf('trial %d  |  %s  |  %g Hz %s', trlRow, cond, Hz, ttl), 'Interpreter', 'none');
end


%%























































%% --- local functions ---
function r = analyseTrial(dat, label, trlRow, winLen, overlapPct, channels, Hz, SNR, SNRrange, foi)
    cfg = [];
    cfg.trials = trlRow;                                        % NOTE: 'trials' (plural)
    trlDat = ft_selectdata(cfg, dat);

    % divide into windows, drop windows with NaNs
    fs       = dat.fsample;
    wlen     = round(winLen * fs);                              % window length in samples
    stepSamp = max(round(wlen * (1 - overlapPct/100)), 1);      % step between window starts
    X        = trlDat.trial{1};
    starts   = 1:stepSamp:(size(X,2) - wlen + 1);
    tWin     = (starts - 1 + wlen/2) / fs;                      % centre time of each window
    fprintf('%s: trial %d, %d trial(s) selected, %.1f s long\n', ...
            label, trlRow, numel(trlDat.trial), size(X,2)/fs);

    winDat = [];
    winDat.label   = trlDat.label;
    winDat.fsample = fs;
    winDat.trial   = {};
    winDat.time    = {};
    keep = false(size(starts));
    for w = 1:numel(starts)
        seg = X(:, starts(w):starts(w)+wlen-1);
        if any(isnan(seg(:)))
            continue
        end
        keep(w) = true;
        winDat.trial{end+1} = seg;
        winDat.time{end+1}  = (0:wlen-1) / fs;
    end
    fprintf('%s: %d of %d windows kept\n', label, sum(keep), numel(keep));
    if ~any(keep)
        error('%s: all windows of this trial contain NaNs.', label);
    end

    % FFT per window
    cfg = [];
    cfg.method     = 'mtmfft';
    cfg.output     = 'pow';
    cfg.taper      = 'hanning';
    cfg.foilim     = foi;
    cfg.pad        = 'nextpow2';
    cfg.keeptrials = 'yes';
    cfg.channel    = channels;
    freqW = ft_freqanalysis(cfg, winDat);

    P = mean(freqW.powspctrm, 2);                               % avg over channels
    P = reshape(P, size(P,1), []);                              % windows x freq
    f = freqW.freq(:)';

    [~, fi]  = min(abs(f - Hz));                                % e.g. 40 Hz bin
    [~, fLo] = min(abs(f - (Hz - SNRrange)));                   % e.g. 39 Hz bin
    [~, fHi] = min(abs(f - (Hz + SNRrange)));                   % e.g. 41 Hz bin

    val = P(:, fi);
    if strcmpi(SNR, 'yes')
        val = val ./ mean(P(:, [fLo fHi]), 2);                  % SNR per window
    end

    p40       = NaN(size(starts));                              % NaN = window removed
    p40(keep) = val;

    r.f = f; r.P = P; r.tWin = tWin; r.p40 = p40; r.nKeep = sum(keep);
end

function h = plotMeanSEM(ax, f, X, col)
    m = mean(X, 1, 'omitnan');
    s = std(X, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(X(:,1))));
    fill(ax, [f fliplr(f)], [m+s fliplr(m-s)], col, ...
        'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    h = plot(ax, f, m, 'Color', col, 'LineWidth', 2);
end