%% loading in LSL file and preprocessing the data
clc; clear all; close all;
% set relevant paths %
gitPath = 'C:\Users\yoelgo\Documents\GitHub\'; % path of the local GitHub
cd([gitPath 'MP_analyses\MirrorPods_ExpAnalysis\']); % path of this specific project in Github
addpath([gitPath 'MP_analyses\extra_functions\']); % add the function in the "extra_functions" folder in the github project
env = setupEnviroment11(); % a custom function which sets all the paths and prepares the variable enviroment (env) for this experiment
clear gitPath

%%
n = 'd65';   % participant ID | preprocessed so far: d47, d65, d62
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
trls       = [9:16 19];
plotMode   = 'dyad';                    % 'dyad' = plot both participants | 'single' = plot one
singleIdx  = 2;                         % used only in 'single' mode: 1 = dat1, 2 = dat2
winLen     = 10;                        % window length (s)
overlapPct = 90;                        % window overlap (%)
channels   = {'Cz'};                    % channels for the spectrum, time course and noise
Hz         = 40;                        % frequency for the time course and topographies
xfreq      = [35 45];                   % FFT x-axis range
SNR        = 'yes';                     % 'yes' = Hz / mean(Hz-SNRrange & Hz+SNRrange) | 'no' = raw power
SNRrange   = 1;                         % distance (Hz) of the neighbouring bins
intervals  = 10;                        % interval length (s) for the trials x intervals topographies
movTrl     = trls(2);                   % trial to play in the topography movie
colors     = {[1.00 0.55 0.10], ...     % orange      -> dat1
              [0.45 0.75 1.00]};        % light blue  -> dat2
chStr      = strjoin(channels, ', ');
ttl        = 'power'; if strcmpi(SNR, 'yes'), ttl = 'SNR'; end
cLab       = sprintf('%g Hz power (\\muV^2)', Hz); if strcmpi(SNR, 'yes'), cLab = 'SNR'; end

allDat    = {dat1, dat2};
allID     = {ID1, ID2};
allLabels = {sprintf('%s EEG1', ID1), sprintf('%s EEG2', ID2)};

switch lower(plotMode)
    case 'dyad'
        pIdx = [1 2];
    case 'single'
        pIdx = singleIdx;
    otherwise
        error('plotMode must be ''dyad'' or ''single''.');
end
IDs    = allID(pIdx);
labels = allLabels(pIdx);

%% --- FFT per window (computed once for all trials and participants) ---
F    = cell(numel(trls), numel(pIdx));  % mtmfft per window, all channels
tWin = cell(numel(trls), numel(pIdx));  % centre time of every window
keep = cell(numel(trls), numel(pIdx));  % windows without NaNs
for i = 1:numel(trls)
    condType = string(allDat{pIdx(1)}.trialinfo{trls(i),1});
    if strcmpi(plotMode, 'dyad') && contains(condType, "solo", 'IgnoreCase', true)
        error('trial %d: condition had only single participation', trls(i));
    end
    for k = 1:numel(pIdx)
        cfg = [];
        cfg.trials  = trls(i);
        cfg.channel = {'all', '-EoG'};
        D = ft_selectdata(cfg, allDat{pIdx(k)});

        cfg = [];
        cfg.length  = winLen;
        cfg.overlap = overlapPct/100;
        W = ft_redefinetrial(cfg, D);
        tWin{i,k} = cellfun(@(t) t(1), W.time) - D.time{1}(1) + winLen/2;
        keep{i,k} = cellfun(@(x) ~any(isnan(x(:))), W.trial);
        fprintf('%s trial %d: %d of %d windows kept\n', labels{k}, trls(i), sum(keep{i,k}), numel(keep{i,k}));

        cfg = [];
        cfg.trials = find(keep{i,k});
        W = ft_selectdata(cfg, W);

        cfg = [];
        cfg.method     = 'mtmfft';
        cfg.output     = 'pow';
        cfg.taper      = 'hanning';
        cfg.pad        = 'nextpow2';
        cfg.keeptrials = 'yes';
        cfg.foilim     = [min(xfreq(1), Hz-SNRrange), max(xfreq(2), Hz+SNRrange)];
        F{i,k} = ft_freqanalysis(cfg, W);
    end
end
fr = F{1,1}.freq;
[~, fi] = min(abs(fr - Hz));                                    % Hz bin
[~, fn] = min(abs(fr(:) - (Hz + [-SNRrange SNRrange])));        % neighbouring bins
%% --- spectrum + Hz time course ---
for i = 1:numel(trls)
    trlRow = trls(i);
    cond   = strjoin(string(allDat{pIdx(1)}.trialinfo{trlRow,1:2}), " ");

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
        chIdx = ismember(F{i,k}.label, channels);
        P = reshape(mean(F{i,k}.powspctrm(:,chIdx,:), 2), size(F{i,k}.powspctrm,1), []);   % windows x freq

        % --- left: mean +- SEM FFT over windows
        m = mean(P, 1);
        s = std(P, 0, 1) ./ sqrt(size(P,1));
        fill(axL, [fr fliplr(fr)], [m+s fliplr(m-s)], c, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        hL(k) = plot(axL, fr, m, 'Color', c, 'LineWidth', 2);

        % --- right: Hz value (power or SNR) of each window over time
        val = P(:, fi);
        if strcmpi(SNR, 'yes'), val = val ./ mean(P(:, fn), 2); end
        p40 = NaN(size(keep{i,k}));
        p40(keep{i,k}) = val;
        plot(axR, tWin{i,k}, p40, 'Color', c, 'LineWidth', 1.2);
        nWinStr(k) = sprintf('%s: %d', labels{k}, sum(keep{i,k}));
    end

    % --- left axis
    xline(axL, Hz, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
    xline(axL, 112/60, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
    xline(axL, 129/60, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
    xlim(axL, xfreq);
    xlabel(axL, 'Frequency (Hz)'); ylabel(axL, 'Power (\muV^2)');
    title(axL, sprintf('FFT (windows averaged - %s)', strjoin(nWinStr, ', ')), 'FontSize', 14, 'Interpreter', 'none');
    legend(axL, hL, labels, 'Interpreter', 'none', 'Location', 'best', 'Box', 'off');

    % --- right axis
    xlabel(axR, 'Time (s)');
    if strcmpi(SNR, 'yes')
        ylabel(axR, sprintf('SNR: %g Hz / mean(%g & %g Hz)', Hz, Hz-SNRrange, Hz+SNRrange));
    else
        ylabel(axR, sprintf('Power at %g Hz (\\muV^2)', Hz));
    end
    title(axR, sprintf('%g Hz %s per %g s window (%g%% overlap)', Hz, ttl, winLen, overlapPct), 'FontSize', 14);
    set([axL axR], 'FontSize', 12, 'LineWidth', 1, 'TickDir','out', 'Box','off');
    if strcmpi(SNR, 'no')                                          % same units -> share y axis
        linkaxes([axL axR], 'y');
        e = floor(log10(max([axL.YLim(2) axR.YLim(2)])));
        axL.YAxis.Exponent = e;
        axR.YAxis.Exponent = e;
    end

    % --- save
    condTag = regexprep(char(cond), '[^\w-]', '_');
    fname = sprintf('nonlinked_%s_%s_trl%d_%gsecWindow_FFT_%gHz_SNR-%s_%s.jpg', ...
        strjoin(unique(IDs, 'stable'), '_'), plotMode, trlRow, winLen, Hz, SNR, condTag);
    figDir = fullfile("C:\Users\yoelgo\Documents\GitHub\MP_analyses\MirrorPods_ExpAnalysis\FreqTagging_Figures", n);   % one subfolder per dyad
    if ~exist(figDir, 'dir'), mkdir(figDir); end

    % --- spectrum + Hz time course cell: replace the saveas line with ---
    saveas(gcf, fullfile(figDir, fname));
end

%% --- static scalp topography (windows averaged) ---
for i = 1:numel(trls)
    trlRow = trls(i);
    cond   = strjoin(string(allDat{pIdx(1)}.trialinfo{trlRow,1:2}), " ");
    T = cell(1, numel(pIdx));
    for k = 1:numel(pIdx)
        T{k} = ft_freqdescriptives([], F{i,k});
        if strcmpi(SNR, 'yes'), T{k}.powspctrm = T{k}.powspctrm ./ mean(T{k}.powspctrm(:, fn), 2); end
    end
    v = cell2mat(cellfun(@(t) t.powspctrm(:, fi), T, 'UniformOutput', false));

    figure('Color','w','Position',[100 100 500*numel(pIdx) 450]);
    for k = 1:numel(pIdx)
        subplot(1, numel(pIdx), k);
        cfg = [];
        cfg.layout       = env.EEG.lay;
        cfg.parameter    = 'powspctrm';
        cfg.xlim         = [Hz Hz];
        cfg.zlim         = [min(v(:)) max(v(:))];      % same colour scale for both participants
        cfg.marker       = 'on';
        cfg.comment      = 'no';
        cfg.colorbar     = 'yes';
        cfg.colorbartext = cLab;
        cfg.figure       = 'gca';
        ft_topoplotER(cfg, T{k});
        title(labels{k}, 'Interpreter', 'none');
    end
    sgtitle(sprintf('trial %d  |  %s  |  %g Hz %s', trlRow, cond, Hz, ttl), 'Interpreter', 'none');
    % --- static scalp topography cell: add after sgtitle(...) inside the trial loop ---
    saveas(gcf, fullfile(figDir, sprintf('topo_%s_trl%d_%gHz_SNR-%s.jpg', n, trlRow, Hz, SNR)));
end

%% --- spectrum + Hz time course + static topographies ---
% most updated figure, including topographies with correct colour coding
for i = 1:numel(trls)
    trlRow = trls(i);
    cond   = strjoin(string(allDat{pIdx(1)}.trialinfo{trlRow,1:2}), " ");

    figure('Color','w','Position',[50 100 1800 700]);
    tl = tiledlayout(2,8,'TileSpacing','loose','Padding','loose');
    title(tl, {sprintf('ID = %s  |  trial %d  |  %s condition  |  channels: %s', ...
        strjoin(unique(IDs, 'stable'), ' & '), trlRow, cond, chStr), ''}, ...      % empty line = space under the main title
        'FontSize', 16, 'FontWeight','bold', 'Interpreter','none');
    axL = nexttile(1, [2 3]); hold(axL,'on');
    axR = nexttile(4, [2 3]); hold(axR,'on');
    hL = gobjects(1, numel(pIdx));
    nWinStr = strings(1, numel(pIdx));
    T = cell(1, numel(pIdx));
    for k = 1:numel(pIdx)
        c = colors{pIdx(k)};
        chIdx = ismember(F{i,k}.label, channels);
        P = reshape(mean(F{i,k}.powspctrm(:,chIdx,:), 2), size(F{i,k}.powspctrm,1), []);   % windows x freq

        % --- left: mean +- SEM FFT over windows
        m = mean(P, 1);
        s = std(P, 0, 1) ./ sqrt(size(P,1));
        fill(axL, [fr fliplr(fr)], [m+s fliplr(m-s)], c, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        hL(k) = plot(axL, fr, m, 'Color', c, 'LineWidth', 2);

        % --- middle: Hz value (power or SNR) of each window over time
        val = P(:, fi);
        if strcmpi(SNR, 'yes'), val = val ./ mean(P(:, fn), 2); end
        p40 = NaN(size(keep{i,k}));
        p40(keep{i,k}) = val;
        plot(axR, tWin{i,k}, p40, 'Color', c, 'LineWidth', 1.2);
        nWinStr(k) = sprintf('%s: %d', labels{k}, sum(keep{i,k}));

        % --- topography data: average over windows
        T{k} = ft_freqdescriptives([], F{i,k});
        if strcmpi(SNR, 'yes'), T{k}.powspctrm = T{k}.powspctrm ./ mean(T{k}.powspctrm(:, fn), 2); end
    end

    % --- left axis
    xline(axL, Hz, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
    xline(axL, 112/60, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
    xline(axL, 129/60, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
    xlim(axL, xfreq);
    xlabel(axL, 'Frequency (Hz)'); ylabel(axL, 'Power (\muV^2)');
    title(axL, {'FFT (windows averaged)', sprintf('windows: %s', strjoin(nWinStr, ', '))}, 'FontSize', 13, 'Interpreter', 'none');
    legend(axL, hL, labels, 'Interpreter', 'none', 'Location', 'best', 'Box', 'off');

    % --- middle axis
    xlabel(axR, 'Time (s)');
    if strcmpi(SNR, 'yes')
        ylabel(axR, sprintf('SNR: %g Hz / mean(%g & %g Hz)', Hz, Hz-SNRrange, Hz+SNRrange));
    else
        ylabel(axR, sprintf('Power at %g Hz (\\muV^2)', Hz));
    end
    title(axR, {sprintf('%g Hz %s over time', Hz, ttl), sprintf('%g s windows, %g%% overlap', winLen, overlapPct)}, 'FontSize', 13);
    set([axL axR], 'FontSize', 12, 'LineWidth', 1, 'TickDir','out', 'Box','off');
    if strcmpi(SNR, 'no')                                          % same units -> share y axis
        linkaxes([axL axR], 'y');
        e = floor(log10(max([axL.YLim(2) axR.YLim(2)])));
        axL.YAxis.Exponent = e;
        axR.YAxis.Exponent = e;
    end

    % --- right: static topographies, EEG1 top, EEG2 bottom (own colour scale each)
    base = 0; if strcmpi(SNR, 'yes'), base = 1; end                 % white = no signal: SNR 1 or power 0
    for k = 1:numel(pIdx)
        if numel(pIdx) == 1, axT = nexttile(7, [2 2]); else, axT = nexttile(7 + 8*(k-1), [1 2]); end
        zl   = [min(T{k}.powspctrm(:, fi)) max(T{k}.powspctrm(:, fi))];
        f    = max(0, (linspace(zl(1), zl(2), 256)' - base) / (zl(2) - base));   % 0 at base (and below), 1 at max
        cmap = [ones(256,1) 1-f 1-f];                              % white -> red
        cfg = [];
        cfg.layout       = env.EEG.lay;
        cfg.parameter    = 'powspctrm';
        cfg.xlim         = [Hz Hz];
        cfg.zlim         = zl;                                     % min to max of this participant
        cfg.colormap     = cmap;
        cfg.marker       = 'on';
        cfg.comment      = 'no';
        cfg.colorbar     = 'yes';
        cfg.colorbartext = cLab;
        cfg.figure       = 'gca';
        ft_topoplotER(cfg, T{k});
        colormap(axT, cmap);
        axis(axT, 'tight');                                        % less white space around the head
        title(axT, labels{k}, 'FontSize', 12, 'Interpreter', 'none');
    end
    % --- save
    condTag = regexprep(char(cond), '[^\w-]', '_');
    fname = sprintf('nonlinked_%s_%s_trl%d_%gsecWindow_FFT_%gHz_SNR-%s_%s.jpg', ...
                    strjoin(unique(IDs, 'stable'), '_'), plotMode, trlRow, winLen, Hz, SNR, condTag);
    figDir = fullfile("C:\Users\yoelgo\Documents\GitHub\MP_analyses\MirrorPods_ExpAnalysis\FreqTagging_Figures", n);   % one subfolder per dyad
    if ~exist(figDir, 'dir'), mkdir(figDir); end
    saveas(gcf, fullfile(figDir, fname));
end
%% --- Hz SNR over time + EEG signal ---
for i = 1:numel(trls)
    trlRow = trls(i);
    cond   = strjoin(string(allDat{pIdx(1)}.trialinfo{trlRow,1:2}), " ");

    figure('Color','w','Position',[50 100 800 300*(1+numel(pIdx))]);
    tl = tiledlayout(1+numel(pIdx), 1, 'TileSpacing','compact','Padding','compact');
    title(tl, {sprintf('ID = %s  |  trial %d  |  %s condition  |  channels: %s', ...
        strjoin(unique(IDs, 'stable'), ' & '), trlRow, cond, chStr), ''}, ...
        'FontSize', 16, 'FontWeight','bold', 'Interpreter','none');
    axS = nexttile; hold(axS,'on');
    axE = gobjects(1, numel(pIdx));
    for k = 1:numel(pIdx)
        c = colors{pIdx(k)};

        % --- top: Hz SNR / power per window
        chIdx = ismember(F{i,k}.label, channels);
        P = reshape(mean(F{i,k}.powspctrm(:,chIdx,:), 2), size(F{i,k}.powspctrm,1), []);
        val = P(:, fi);
        if strcmpi(SNR, 'yes'), val = val ./ mean(P(:, fn), 2); end
        p40 = NaN(size(keep{i,k}));
        p40(keep{i,k}) = val;
        plot(axS, tWin{i,k}, p40, 'Color', c, 'LineWidth', 1.2);

        % --- below: EEG signal (0.5 Hz high-pass, mean over channels)
        cfg = [];
        cfg.trials  = trlRow;
        cfg.channel = channels;
        D = ft_selectdata(cfg, allDat{pIdx(k)});
        nanIdx = isnan(D.trial{1});
        D.trial{1}(nanIdx) = 0;                                    % filter cannot run over NaNs
        cfg = [];
        cfg.hpfilter   = 'yes';
        cfg.hpfreq     = 0.5;
        cfg.hpfilttype = 'firws';
        D = ft_preprocessing(cfg, D);
        D.trial{1}(nanIdx) = NaN;                                  % put the gaps back

        axE(k) = nexttile; hold(axE(k),'on');
        plot(axE(k), D.time{1} - D.time{1}(1), mean(D.trial{1}, 1), 'Color', c, 'LineWidth', 0.5);
        ylabel(axE(k), 'Amplitude (\muV)');
        title(axE(k), sprintf('%s: EEG (%s, 0.5 Hz high-pass)', labels{k}, chStr), 'FontSize', 13, 'Interpreter', 'none');
    end

    if strcmpi(SNR, 'yes')
        ylabel(axS, sprintf('SNR: %g Hz', Hz));
    else
        ylabel(axS, sprintf('Power at %g Hz (\\muV^2)', Hz));
    end
    title(axS, sprintf('%g Hz %s per %g s window (%g%% overlap)', Hz, ttl, winLen, overlapPct), 'FontSize', 13);
    legend(axS, labels, 'Interpreter', 'none', 'Location', 'best', 'Box', 'off');
    xlabel(axE(end), 'Time (s)');
    linkaxes([axS axE], 'x');
    xlim(axS, [0, D.time{1}(end) - D.time{1}(1)]);   % x axis = trial length, linkaxes applies it to all panels
    set([axS axE], 'FontSize', 12, 'LineWidth', 1, 'TickDir','out', 'Box','off');

    % --- save
    condTag = regexprep(char(cond), '[^\w-]', '_');
    fname = sprintf('SNRandEEG_%s_%s_trl%d_%gsecWindow_%gHz_SNR-%s_%s.jpg', ...
                    strjoin(unique(IDs, 'stable'), '_'), plotMode, trlRow, winLen, Hz, SNR, condTag);
    %saveas(gcf, fullfile(figDir, fname));
end