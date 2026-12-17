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


%% settings
trls       = 1:numel(dat1.trial);
winLen     = 5;
overlapPct = 90;
channels   = {'FC1','FC2'};
Hz         = 40;
xfreq      = [Hz-5 Hz+5];
SNR        = 'yes';
SNRrange   = 1;

allDat = {dat1, dat2};
labels = {[ID1 ' EEG1'], [ID2 ' EEG2']};
colors = {[1.00 0.55 0.10], [0.45 0.75 1.00]};
x = 1
%% frequency analysis (all trials, both participants)
freq = [];
t    = [];
for p = 1:2
    for i = 1:length(trls)
        cfg = [];
        cfg.trials = trls(i);
        trlDat = ft_selectdata(cfg, allDat{p});

        cfg = [];
        cfg.length  = winLen;
        cfg.overlap = overlapPct/100;
        winDat = ft_redefinetrial(cfg, trlDat);

        keep = cellfun(@(x) ~any(isnan(x(:))), winDat.trial);
        t{p,i} = (winDat.sampleinfo(keep,1) - winDat.sampleinfo(1,1)) / winDat.fsample + winLen/2;

        cfg = [];
        cfg.method      = 'mtmfft';
        cfg.output      = 'pow';
        cfg.taper       = 'hanning';
        cfg.foi         = 2:1/winLen:45;
        cfg.pad         = 'nextpow2';
        cfg.keeptrials  = 'yes';
        cfg.channel     = channels;
        cfg.avgoverchan = 'yes';
        cfg.trials      = find(keep);
        freq{p,i} = ft_freqanalysis(cfg, winDat);

        disp([labels{p} ', trial ' num2str(trls(i)) ': ' num2str(sum(keep)) ' of ' num2str(length(keep)) ' windows kept']);
    end
end

%% plot
plotTrls = [20:22]; % dyad trials in d47 is 9:16 and 19

for i = 1:length(plotTrls)
    cond = strjoin(string(dat1.trialinfo{plotTrls(i),1:2}), " ");
    figure('Color','w','Position',[100 100 1400 550]);

    for p = 1:2
        f = freq{p,i}.freq;
                P = reshape(mean(freq{p,i}.powspctrm,2), size(freq{p,i}.powspctrm,1), []);   % windows x freq (avg over channels)

        % fft (mean +- SEM over windows)
        subplot(1,2,1); hold on
        m = mean(P,1);
        s = std(P,0,1) / sqrt(size(P,1));
        fill([f fliplr(f)], [m+s fliplr(m-s)], colors{p}, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        y(p) = plot(f, m, 'Color', colors{p}, 'LineWidth', 2);

        % Hz over time
        [~, fi]  = min(abs(f - Hz));
        [~, fLo] = min(abs(f - (Hz-SNRrange)));
        [~, fHi] = min(abs(f - (Hz+SNRrange)));
        val = P(:,fi);
        if strcmp(SNR, 'yes')
            val = val ./ mean(P(:,[fLo fHi]),2);
        end
        subplot(1,2,2); hold on
        plot(t{p,i}, val, 'Color', colors{p}, 'LineWidth', 1.2);
    end

    subplot(1,2,1)
    xline(Hz, '--k', 'HandleVisibility', 'off');
    xlim(xfreq);
    xlabel('Frequency (Hz)')
    ylabel('Power (\muV^2)')
    title('fft (windows averaged)', 'FontSize', 14)
    legend(y, labels, 'Interpreter', 'none', 'Box', 'off')

    subplot(1,2,2)
    xlabel('Time (s)')
    if strcmp(SNR, 'yes')
        yline(1, ':k');
        ylabel(sprintf('SNR: %g Hz / mean(%g & %g Hz)', Hz, Hz-SNRrange, Hz+SNRrange))
    else
        ylabel(sprintf('Power at %g Hz (\\muV^2)', Hz))
    end
    title(sprintf('%g Hz per %g s window (%g%% overlap)', Hz, winLen, overlapPct), 'FontSize', 14)

    sgtitle(sprintf('ID = %s & %s | trial %d | %s | channels: %s', ID1, ID2, plotTrls(i), cond, strjoin(channels, ', ')), ...
        'FontSize', 16, 'Interpreter', 'none');

    %saveas(gcf, fullfile('C:\Users\yoelgo\Documents\GitHub\MP_analyses\MirrorPods_ExpAnalysis\FreqTagging_Figures\', ...
    %    [ID1 '_' ID2 '_trl' int2str(plotTrls(i)) '_' int2str(winLen) 'secWindow_' int2str(Hz) 'Hz_SNR-' SNR '.jpg']))
end