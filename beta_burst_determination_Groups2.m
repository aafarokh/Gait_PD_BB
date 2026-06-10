% Corrected script for beta-burst extraction and STN+ / STN- grouping
tic
clearvars
close all

%------------------Paths (update as needed)
ICremovedPath = '/Users/amirali/Desktop/Grigioni Work/PD_Gait_SW/CleanedEEG/Heel_to_Toe/EEG_LFP_EMG_ECG_KIN/separate_trials_cleaned/';
directorypath = ICremovedPath;
savingpath = '/Users/amirali/Desktop/PD_Gait_SW/Results/Beta bursts/TinkMethod/';

Fs = 400; Ts = 1/Fs; fn = Fs/2; srate = Fs;

files = dir(fullfile(directorypath,'*.mat'));
filenames = {files.name};

% Filter design 5-40 Hz
Hd3 = designfilt('bandpassiir', ...
    'StopbandFrequency1',5,'PassbandFrequency1',7,'PassbandFrequency2',38,'StopbandFrequency2',40,...
    'StopbandAttenuation1',60,'PassbandRipple',1,'StopbandAttenuation2',60,'SampleRate',Fs,...
    'MatchExactly','stopband');

thr = 1;      % Canessa
pctl = 75;    % Tinkhauser (unused here)

% STN- subject+channel mapping: subjects for which Left channel is STN-
minusList = [1 4 5 7 8];

% Initialize accumulators
BBs = []; BBw = [];
BBsPlus = []; BBsMinus = []; BBwPlus = []; BBwMinus = [];
BBs_ind_L = cell(1,length(filenames)); BBs_ind_R = cell(1,length(filenames));
BBw_ind_L = cell(1,length(filenames)); BBw_ind_R = cell(1,length(filenames));
BBs_rate = []; BBw_rate = [];
BB_R_left = nan(length(filenames),2,50); % pre-size; third dim may expand
BB_R_right = nan(length(filenames),2,50);

for i = 1:length(filenames)
    fprintf('patient #%d: %s\n', i, filenames{i})
    S = load(fullfile(directorypath,filenames{i}));
    if exist('lfp_cleaned','var') || isfield(S,'lfp_cleaned')
        lfp = S.lfp_cleaned;
    elseif isfield(S,'lfp')
        lfp = S.lfp;
    else
        error('No LFP variable found in %s', filenames{i})
    end

    Ntr = size(lfp,3);

    for side = 1:2
        sidename = ternary(side==1,'Left','Right');
        fprintf('  %s\n', sidename);

        for state = 1:2
            if state==1, disp('    Stand'); else disp('    Walk'); end

            % find nonempty trials and preallocate Pws
            nonemptyIdx = find(cellfun(@(x) ~isempty(x), lfp(side,state,:)));
            nNon = numel(nonemptyIdx);
            if nNon==0
                fprintf('    No trials for side %d state %d\n', side, state);
                continue
            end
            Pws = zeros(2^8+1, nNon);

            counter_dur = [];
            counter_amp = [];

            for k = 1:nNon
                nt = nonemptyIdx(k);
                sig = lfp{side,state,nt};
                if isempty(sig), continue; end

                % preprocess
                sig = sig - mean(sig);
                sig = filter(Hd3, sig);

                % PSD
                [p0,f0] = pwelch(sig, Fs, Fs/2, [], Fs);
                tot_interval = find(f0>=4 & f0<95);
                if isempty(tot_interval)
                    continue
                end
                LFP_total_power = trapz(p0(tot_interval)) * 1e6;
                if LFP_total_power==0, continue; end
                Pws(:,k) = (p0 .* f0) / LFP_total_power;

                % beta peak (11:31 Hz)
                brange = 11:31;
                prange = Pws(brange,k);
                [~, locmax] = max(prange);
                beta_peak = brange(locmax);

                % wavelet, envelope, zscore
                wvl = morlet_wavelet(sig, Fs, beta_peak);
                rwvl = squeeze(real(wvl(1,1,:)));
                rwvl = rwvl(~isnan(rwvl));
                if isempty(rwvl), continue; end
                rwvl = zscore(rwvl);
                [burst_envelope, ~] = envelope(rwvl);

                % burst detection (Canessa)
                [bdur, bamp] = burst_analysis(burst_envelope', Fs, thr);

                % robust extraction
                rows = [];
                if ~isempty(bdur) && ~isempty(bdur{1}) && ~isempty(bamp) && ~isempty(bamp{1})
                    dur = bdur{1}(:);
                    amp = bamp{1}(:);
                    n = min(numel(dur), numel(amp));
                    rows = [dur(1:n), amp(1:n)];
                end

                % determine STN- membership mapping
                isMinus = ismember(i, minusList);
                % mapping logic: original code used (isMinus && side==1) || (~isMinus && side==2)
                if (isMinus && side==1) || (~isMinus && side==2)
                    if state==1
                        BBsMinus = [BBsMinus; rows];
                        BBs_ind_L{i} = [BBs_ind_L{i}; rows]; % for side==1, stored in _L
                    else
                        BBwMinus = [BBwMinus; rows];
                        BBw_ind_L{i} = [BBw_ind_L{i}; rows];
                    end
                else
                    if state==1
                        BBsPlus = [BBsPlus; rows];
                        BBs_ind_R{i} = [BBs_ind_R{i}; rows]; % for side==2 stored in _R
                    else
                        BBwPlus = [BBwPlus; rows];
                        BBw_ind_R{i} = [BBw_ind_R{i}; rows];
                    end
                end

                % pooled regardless of STN group
                if ~isempty(rows)
                    if state==1
                        BBs = [BBs; rows];
                    else
                        BBw = [BBw; rows];
                    end
                end

                % burst rate per trial (bursts per second)
                durCount = 0;
                if ~isempty(bdur) && ~isempty(bdur{1})
                    durCount = numel(bdur{1});
                end
                trialDuration_s = numel(sig) / Fs;
                rate = 0;
                if trialDuration_s > 0
                    rate = durCount / trialDuration_s;
                end
                if state==1
                    BBs_rate = [BBs_rate; rate];
                    if side==1
                        BB_R_left(i,state,nt) = rate;
                    else
                        BB_R_right(i,state,nt) = rate;
                    end
                else
                    BBw_rate = [BBw_rate; rate];
                    if side==1
                        BB_R_left(i,state,nt) = rate;
                    else
                        BB_R_right(i,state,nt) = rate;
                    end
                end

                % append to counters for per-subject storage
                if ~isempty(rows)
                    counter_dur = [counter_dur; rows(:,1)];
                    counter_amp = [counter_amp; rows(:,2)];
                end
            end % trials

            % store per-subject per-side per-state
            if side==1 && state==1
                BBs_ind_L{i} = [BBs_ind_L{i}; counter_dur, counter_amp];
            elseif side==1 && state==2
                BBw_ind_L{i} = [BBw_ind_L{i}; counter_dur, counter_amp];
            elseif side==2 && state==1
                BBs_ind_R{i} = [BBs_ind_R{i}; counter_dur, counter_amp];
            elseif side==2 && state==2
                BBw_ind_R{i} = [BBw_ind_R{i}; counter_dur, counter_amp];
            end

        end % state
    end % side
end % subjects

% Statistical tests: operate on columns separately
if ~isempty(BBs) && ~isempty(BBw)
    if size(BBs,2) >= 1 && size(BBw,2) >= 1
        [h_dur,p_dur] = ttest2(BBs(:,1), BBw(:,1));
    else
        h_dur = NaN; p_dur = NaN;
    end
    if size(BBs,2) >= 2 && size(BBw,2) >= 2
        [h_amp,p_amp] = ttest2(BBs(:,2), BBw(:,2));
    else
        h_amp = NaN; p_amp = NaN;
    end
else
    h_dur = NaN; p_dur = NaN; h_amp = NaN; p_amp = NaN;
end

% STN group rates aggregation (using BB_R_left and BB_R_right)
BBr_s_plus = cell(1,length(filenames));
BBr_w_plus = cell(1,length(filenames));
BBr_s_minus = cell(1,length(filenames));
BBr_w_minus = cell(1,length(filenames));

for i = 1:length(filenames)
    if ismember(i, minusList)
        % for minusList subjects, left is STN- (so right is STN+)
        BBr_s_minus{i} = nonzeros(squeeze(BB_R_left(i,1,:)));
        BBr_w_minus{i} = nonzeros(squeeze(BB_R_left(i,2,:)));
        BBr_s_plus{i}  = nonzeros(squeeze(BB_R_right(i,1,:)));
        BBr_w_plus{i}  = nonzeros(squeeze(BB_R_right(i,2,:)));
    else
        % otherwise left is STN+ and right is STN-
        BBr_s_plus{i}  = nonzeros(squeeze(BB_R_left(i,1,:)));
        BBr_w_plus{i}  = nonzeros(squeeze(BB_R_left(i,2,:)));
        BBr_s_minus{i} = nonzeros(squeeze(BB_R_right(i,1,:)));
        BBr_w_minus{i} = nonzeros(squeeze(BB_R_right(i,2,:)));
    end
end

% combine across subjects for group tests
BBr_s_plus_all = vertcat(BBr_s_plus{:});
BBr_w_plus_all = vertcat(BBr_w_plus{:});
BBr_s_minus_all = vertcat(BBr_s_minus{:});
BBr_w_minus_all = vertcat(BBr_w_minus{:});

if ~isempty(BBr_s_plus_all) && ~isempty(BBr_w_plus_all)
    [hxp, pxp] = ttest2(BBr_s_plus_all, BBr_w_plus_all);
else
    hxp = NaN; pxp = NaN;
end
if ~isempty(BBr_s_minus_all) && ~isempty(BBr_w_minus_all)
    [hxm, pxm] = ttest2(BBr_s_minus_all, BBr_w_minus_all);
else
    hxm = NaN; pxm = NaN;
end


%%
% Example plots (kept minimal)
figure;
subplot(1,3,1);
if ~isempty(BBs_rate) && ~isempty(BBw_rate)
    scatter(ones(1,numel(BBs_rate)), BBs_rate, 'b'); hold on;
    scatter(2*ones(1,numel(BBw_rate)), BBw_rate, 'b');
    plot([1,2],[mean(BBs_rate), mean(BBw_rate)],'r-*');
end
xlim([0 3]); title('Beta burst rates (all)'); xticks([1 2]); xticklabels({'S','W'});

subplot(1,3,2);
if ~isempty(BBs)
    scatter(ones(1,size(BBs,1)), BBs(:,1), 'b'); hold on;
end
if ~isempty(BBw)
    scatter(2*ones(1,size(BBw,1)), BBw(:,1), 'b');
    plot([1,2],[mean(BBs(:,1)), mean(BBw(:,1))],'r-*');
end
xlim([0 3]); title('Burst durations'); xticks([1 2]); xticklabels({'S','W'});

subplot(1,3,3);
if ~isempty(BBs)
    scatter(ones(1,size(BBs,1)), BBs(:,2), 'b'); hold on;
end
if ~isempty(BBw)
    scatter(2*ones(1,size(BBw,1)), BBw(:,2), 'b');
    plot([1,2],[mean(BBs(:,2)), mean(BBw(:,2))],'r-*');
end
xlim([0 3]); title('Burst amplitudes'); xticks([1 2]); xticklabels({'S','W'});

toc

% Helper function: ternary inline
function out = ternary(cond,a,b)
    if cond, out = a; else out = b; end
end


for i = 1:length(filenames)
    BBs_ind{i} = vertcat(BBs_ind_L{i}, BBs_ind_R{i});
    BBw_ind{i} = vertcat(BBw_ind_L{i}, BBw_ind_R{i});
end

% ---------- Prepare per-subject STN+ / STN- indices ----------
nSub = length(filenames);
BBsPlus_ind = cell(1,nSub);
BBwPlus_ind = cell(1,nSub);
BBsMinus_ind = cell(1,nSub);
BBwMinus_ind = cell(1,nSub);

for i = 1:nSub
    if ismember(i, minusList)
        % left is STN- , right is STN+
        BBsMinus_ind{i} = BBs_ind_L{i};
        BBwMinus_ind{i} = BBw_ind_L{i};
        BBsPlus_ind{i}  = BBs_ind_R{i};
        BBwPlus_ind{i}  = BBw_ind_R{i};
    else
        % left is STN+ , right is STN-
        BBsPlus_ind{i}  = BBs_ind_L{i};
        BBwPlus_ind{i}  = BBw_ind_L{i};
        BBsMinus_ind{i} = BBs_ind_R{i};
        BBwMinus_ind{i} = BBw_ind_R{i};
    end
end

% ---------- Build group-level rate cells for STN+ / STN- ----------
BBr_s_plus = cell(1,nSub); BBr_w_plus = cell(1,nSub);
BBr_s_minus = cell(1,nSub); BBr_w_minus = cell(1,nSub);

for i = 1:nSub
    % use nonzeros to drop empty entries in BB_R_* (these may be NaNs)
    BBr_s_plus{i}  = nonzeros(squeeze(BB_R_right(i,1,:))); % placeholders; will swap below if needed
    BBr_w_plus{i}  = nonzeros(squeeze(BB_R_right(i,2,:)));
    BBr_s_minus{i} = nonzeros(squeeze(BB_R_left(i,1,:)));
    BBr_w_minus{i} = nonzeros(squeeze(BB_R_left(i,2,:)));
end

% Correct mapping according to minusList (reassign cells where left==STN+)
for i = 1:nSub
    if ~ismember(i, minusList)
        % for these, left is STN+ and right is STN-; swap
        BBr_s_plus{i}  = nonzeros(squeeze(BB_R_left(i,1,:)));
        BBr_w_plus{i}  = nonzeros(squeeze(BB_R_left(i,2,:)));
        BBr_s_minus{i} = nonzeros(squeeze(BB_R_right(i,1,:)));
        BBr_w_minus{i} = nonzeros(squeeze(BB_R_right(i,2,:)));
    end
end

% concatenate group arrays (guard empties)
BBr_s_plus_all  = vertcat(BBr_s_plus{:});
BBr_w_plus_all  = vertcat(BBr_w_plus{:});
BBr_s_minus_all = vertcat(BBr_s_minus{:});
BBr_w_minus_all = vertcat(BBr_w_minus{:});

% group tests (safe)
if ~isempty(BBr_s_plus_all) && ~isempty(BBr_w_plus_all)
    [hxp, pxp] = ttest2(BBr_s_plus_all, BBr_w_plus_all);
else
    hxp = NaN; pxp = NaN;
end
if ~isempty(BBr_s_minus_all) && ~isempty(BBr_w_minus_all)
    [hxm, pxm] = ttest2(BBr_s_minus_all, BBr_w_minus_all);
else
    hxm = NaN; pxm = NaN;
end

% Also compute per-subject mean rates for plotting (NaN if empty)
mBBrSplus = nan(1,nSub); mBBrWplus = nan(1,nSub);
mBBrSminus = nan(1,nSub); mBBrWminus = nan(1,nSub);
for i = 1:nSub
    if ~isempty(BBr_s_plus{i}),  mBBrSplus(i)  = mean(BBr_s_plus{i}(:)); end
    if ~isempty(BBr_w_plus{i}),  mBBrWplus(i)  = mean(BBr_w_plus{i}(:)); end
    if ~isempty(BBr_s_minus{i}), mBBrSminus(i) = mean(BBr_s_minus{i}(:)); end
    if ~isempty(BBr_w_minus{i}), mBBrWminus(i) = mean(BBr_w_minus{i}(:)); end
end

% ---------- Plotting (2x3) ----------
figure('Color','w');

% STN+ durations (S vs W) with individuals
ax1 = subplot(2,3,1); hold(ax1,'on');
for i = 1:nSub
    if ~isempty(BBsPlus_ind{i}) && ~isempty(BBwPlus_ind{i})
        % plot subject line between means (S to W)
        sx = mean(BBsPlus_ind{i}(:,1)); wx = mean(BBwPlus_ind{i}(:,1));
        plot([1,2],[sx, wx],'-','Color',[0.3 0.3 0.8],'LineWidth',0.8);
    end
end
% group mean
if ~isempty(BBsPlus) && ~isempty(BBwPlus)
    plot([1,2],[mean(BBsPlus(:,1)), mean(BBwPlus(:,1))],'r-*','LineWidth',1.2);
end
% significance marker
if exist('pxp','var') && pxp < 0.06
    plot(1.5, max([500, get(gca,'YLim')]), 'k-*'); % place above Y limits (or fixed)
end
xlim([0 3]); ylim([0 500]);
title({'Beta burst durations','during S and W states, STN+'});
ylabel('beta burst duration (ms)');
set(gca,'XTick',[1 2],'XTickLabel',{'S','W'}, 'FontSize',12);

% STN+ amplitudes
ax2 = subplot(2,3,2); hold(ax2,'on');
for i = 1:nSub
    if ~isempty(BBsPlus_ind{i}) && ~isempty(BBwPlus_ind{i})
        sy = mean(BBsPlus_ind{i}(:,2)); wy = mean(BBwPlus_ind{i}(:,2));
        plot([1,2],[sy, wy],'-','Color',[0.3 0.3 0.8],'LineWidth',0.8);
    end
end
if ~isempty(BBsPlus) && ~isempty(BBwPlus)
    plot([1,2],[mean(BBsPlus(:,2)), mean(BBwPlus(:,2))],'r-*','LineWidth',1.2);
end
if exist('pxp','var') && pxp < 0.06
    plot(1.5, max([4, get(gca,'YLim')]), 'k-*');
end
xlim([0 3]); ylim([0 4]);
title({'Beta burst amplitudes','during S and W states, STN+'});
ylabel('beta burst amplitude (a.u.)');
set(gca,'XTick',[1 2],'XTickLabel',{'S','W'}, 'FontSize',12);

% STN+ burst rates (per-subject lines)
ax3 = subplot(2,3,3); hold(ax3,'on');
for i = 1:nSub
    if ~isnan(mBBrSplus(i)) || ~isnan(mBBrWplus(i))
        plot([1,2],[mBBrSplus(i), mBBrWplus(i)],'-','Color',[0.2 0.6 0.2],'LineWidth',0.8);
    end
end
% group mean
if any(~isnan(mBBrSplus)) && any(~isnan(mBBrWplus))
    plot([1,2],[nanmean(mBBrSplus), nanmean(mBBrWplus)],'r-*','LineWidth',1.2);
end
if exist('pxp','var') && pxp < 0.05
    plot(1.5, max([4, get(gca,'YLim')]), 'k-*');
end
xlim([0 3]); ylim([0 4]);
title({'Beta burst rates','during S and W states, STN+'});
ylabel('beta burst rate (Hz)');
set(gca,'XTick',[1 2],'XTickLabel',{'S','W'}, 'FontSize',12);

% STN- durations
ax4 = subplot(2,3,4); hold(ax4,'on');
for i = 1:nSub
    if ~isempty(BBsMinus_ind{i}) && ~isempty(BBwMinus_ind{i})
        sx = mean(BBsMinus_ind{i}(:,1)); wx = mean(BBwMinus_ind{i}(:,1));
        plot([1,2],[sx, wx],'-','Color',[0.6 0.2 0.2],'LineWidth',0.8);
    end
end
if ~isempty(BBsMinus) && ~isempty(BBwMinus)
    plot([1,2],[mean(BBsMinus(:,1)), mean(BBwMinus(:,1))],'r-*','LineWidth',1.2);
end
if exist('pxm','var') && pxm < 0.06
    plot(1.5, max([500, get(gca,'YLim')]), 'k-*');
end
xlim([0 3]); ylim([0 500]);
title({'Beta burst durations','during S and W states, STN-'});
ylabel('beta burst duration (ms)');
set(gca,'XTick',[1 2],'XTickLabel',{'S','W'}, 'FontSize',12);

% STN- amplitudes
ax5 = subplot(2,3,5); hold(ax5,'on');
for i = 1:nSub
    if ~isempty(BBsMinus_ind{i}) && ~isempty(BBwMinus_ind{i})
        sy = mean(BBsMinus_ind{i}(:,2)); wy = mean(BBwMinus_ind{i}(:,2));
        plot([1,2],[sy, wy],'-','Color',[0.6 0.2 0.2],'LineWidth',0.8);
    end
end
if ~isempty(BBsMinus) && ~isempty(BBwMinus)
    plot([1,2],[mean(BBsMinus(:,2)), mean(BBwMinus(:,2))],'r-*','LineWidth',1.2);
end
if exist('pxm','var') && pxm < 0.06
    plot(1.5, max([4, get(gca,'YLim')]), 'k-*');
end
xlim([0 3]); ylim([0 4]);
title({'Beta burst amplitudes','during S and W states, STN-'});
ylabel('beta burst amplitude (a.u.)');
set(gca,'XTick',[1 2],'XTickLabel',{'S','W'}, 'FontSize',12);

% STN- burst rates
ax6 = subplot(2,3,6); hold(ax6,'on');
for i = 1:nSub
    if ~isnan(mBBrSminus(i)) || ~isnan(mBBrWminus(i))
        plot([1,2],[mBBrSminus(i), mBBrWminus(i)],'-','Color',[0.2 0.2 0.6],'LineWidth',0.8);
    end
end
if any(~isnan(mBBrSminus)) && any(~isnan(mBBrWminus))
    plot([1,2],[nanmean(mBBrSminus), nanmean(mBBrWminus)],'r-*','LineWidth',1.2);
end
if exist('pxm','var') && pxm < 0.05
    plot(1.5, max([4, get(gca,'YLim')]), 'k-*');
end
xlim([0 3]); ylim([0 4]);
title({'Beta burst rates','during S and W states, STN-'});
ylabel('beta burst rate (Hz)');
set(gca,'XTick',[1 2],'XTickLabel',{'S','W'}, 'FontSize',12);

% Tidy up
set([ax1 ax2 ax3 ax4 ax5 ax6],'Box','on');

%%
% Ensure BBsPlus_ind, BBwPlus_ind, BBsMinus_ind, BBwMinus_ind exist

% Select non-empty cells
ok_s_plus  = ~cellfun(@isempty, BBsPlus_ind);
ok_w_plus  = ~cellfun(@isempty, BBwPlus_ind);
ok_s_minus = ~cellfun(@isempty, BBsMinus_ind);
ok_w_minus = ~cellfun(@isempty, BBwMinus_ind);

% Pool first column (durations) across subjects (only from non-empty cells)
% build cell array of first-column vectors for non-empty cells that have at least one column
mask = ~cellfun(@isempty, BBsPlus_ind) & cellfun(@(c) size(c,2)>=1, BBsPlus_ind);
if any(mask)
    colCells = cellfun(@(c) c(:,1), BBsPlus_ind(mask), 'UniformOutput', false);
    BBd_s_plus_all = vertcat(colCells{:});
else
    BBd_s_plus_all = [];
end

mask = ~cellfun(@isempty, BBsMinus_ind) & cellfun(@(c) size(c,2)>=1, BBsMinus_ind);
if any(mask)
    colCells = cellfun(@(c) c(:,1), BBsMinus_ind(mask), 'UniformOutput', false);
    BBd_s_minus_all = vertcat(colCells{:});
else
    BBd_s_minus_all = [];
end

mask = ~cellfun(@isempty, BBwPlus_ind) & cellfun(@(c) size(c,2)>=1, BBwPlus_ind);
if any(mask)
    colCells = cellfun(@(c) c(:,1), BBwPlus_ind(mask), 'UniformOutput', false);
    BBd_w_plus_all = vertcat(colCells{:});
else
    BBd_w_plus_all = [];
end

mask = ~cellfun(@isempty, BBwMinus_ind) & cellfun(@(c) size(c,2)>=1, BBwMinus_ind);
if any(mask)
    colCells = cellfun(@(c) c(:,1), BBwMinus_ind(mask), 'UniformOutput', false);
    BBd_w_minus_all = vertcat(colCells{:});
else
    BBd_w_minus_all = [];
end

% Two-sample t-tests on pooled durations (S vs W) for STN+ and STN-
if ~isempty(BBd_s_plus_all) && ~isempty(BBd_w_plus_all)
    [hxp, pxp] = ttest2(BBd_s_plus_all, BBd_w_plus_all);
else
    hxp = NaN; pxp = NaN;
end

if ~isempty(BBd_s_minus_all) && ~isempty(BBd_w_minus_all)
    [hxm, pxm] = ttest2(BBd_s_minus_all, BBd_w_minus_all);
else
    hxm = NaN; pxm = NaN;
end

% Print results
fprintf('STN+ pooled counts: S=%d  W=%d   p = %.4g (h=%d)\n', numel(BBd_s_plus_all), numel(BBd_w_plus_all), pxp, hxp);
fprintf('STN- pooled counts: S=%d  W=%d   p = %.4g (h=%d)\n', numel(BBd_s_minus_all), numel(BBd_w_minus_all), pxm, hxm);


% save beta_bursts_info.mat


%%
figure; 
ax1=subplot(1,3,1);
for i=1:length(filenames)
%     scatter(ones(1,length(BBs_ind{i}(:,1))),BBs_ind{i}(:,1)); hold on; scatter(1,mean(BBs_ind{i}(:,1))); hold on;
%     scatter(2*ones(1,length(BBw_ind{i}(:,1))),BBw_ind{i}(:,1)); hold on; scatter(2,mean(BBw_ind{i}(:,1))); hold on;
    plot([1,2],[mean(BBs_ind{i}(:,1)),mean(BBw_ind{i}(:,1))]); hold on
end
plot([1,2],[mean(BBs(:,1)),mean(BBw(:,1))],'r-*','Linewidth',1); hold on
% if pval(1)<0.06
%     plot(1.5,300,'k-*')
% end
xlim([0 3])
title({'Beta burst durations', 'during S and W states'})
ylabel('beta burst duration (ms)')
xticklabels({'','S','W',''})
set(gca,'FontSize',12)
hold on;
ax2=subplot(1,3,2);
for i=1:length(filenames)
%     scatter(ones(1,length(BBs_ind{i}(:,2))),BBs_ind{i}(:,2)); hold on; scatter(1,mean(BBs_ind{i}(:,2))); hold on;
%     scatter(2*ones(1,length(BBw_ind{i}(:,2))),BBw_ind{i}(:,2)); hold on; scatter(2,mean(BBw_ind{i}(:,2))); hold on;
    plot([1,2],[mean(BBs_ind{i}(:,2)),mean(BBw_ind{i}(:,2))]); hold on
end
plot([1,2],[mean(BBs(:,2)),mean(BBw(:,2))],'r-*','Linewidth',1); hold on
% if pval(2)<0.06
%     plot(1.5,300,'k-*')
% end
xlim([0 3])
title({'Beta burst amplitudes', 'during S and W states'})
ylabel('beta burst amplitude (a.u.)')
xticklabels({'','S','W',''})
set(gca,'FontSize',12)
hold on
ax3=subplot(1,3,3);
for i=1:length(filenames)
    BB_R_allSides_S{i} = [nonzeros(BB_R_left(i,1,:));nonzeros(BB_R_right(i,1,:))];
    BB_R_allSides_W{i} = [nonzeros(BB_R_left(i,2,:));nonzeros(BB_R_right(i,2,:))];

%     scatter(ones(1,length(BB_R_allSides_S{i})),BB_R_allSides_S{i}); hold on; scatter(1,mean(BB_R_allSides_S{i})); hold on;
%     scatter(2*ones(1,length(BB_R_allSides_W{i})),BB_R_allSides_W{i}); hold on; scatter(1,mean(BB_R_allSides_W{i})); hold on;
    plot([1,2],[mean(BB_R_allSides_S{i}),mean(BB_R_allSides_W{i})]); hold on
end
plot([1,2],[mean([nonzeros(BB_R_left(:,1,:));nonzeros(BB_R_right(:,1,:))]),mean([nonzeros(BB_R_left(:,2,:));nonzeros(BB_R_right(:,2,:))])],'r-*','Linewidth',1); hold on
[hx, px]=ttest2([nonzeros(BB_R_left(:,1,:));nonzeros(BB_R_right(:,1,:))],[nonzeros(BB_R_left(:,2,:));nonzeros(BB_R_right(:,2,:))]);
% if px<=0.05
%     plot(1.5,1,'k-*')
% end
xlim([0 3])
title({'Beta burst rates', 'during S and W states'})
ylabel('beta burst rate (Hz)')
xticklabels({'','S','W',''})
set(gca,'FontSize',12)

% saveas(gca,[savingpath,'BetaBurst_All_w_Indiv'],'fig')
% saveas(gca,[savingpath,'BetaBurst_All_w_Indiv'],'jpg')
% % close  
%%
% To plot the same as the second figure (grouped subjects +/-) but also
% indicate individuls as well:
figure;
ax1=subplot(2,3,1);
for i=1:length(filenames)
    if ~isempty(BBsPlus_ind{i}) && ~isempty(BBwPlus_ind{i})
%         scatter(ones(1,length(BBsPlus_ind{i}(:,1))),BBsPlus_ind{i}(:,1)); hold on; %scatter(1,mean(BBs_ind{i}(:,1)),'MarkerFaceColor','r'); hold on;
%         scatter(2*ones(1,length(BBwPlus_ind{i}(:,1))),BBwPlus_ind{i}(:,1)); hold on; %scatter(2,mean(BBw(:,1)),'MarkerFaceColor','r');
        plot([1,2],[mean(BBsPlus_ind{i}(:,1)),mean(BBwPlus_ind{i}(:,1))]); hold on
    end
end
plot([1,2],[mean(BBsPlus(:,1)),mean(BBwPlus(:,1))],'r-*','LineWidth',1); hold on
% if pxp(1)<0.05
%     plot(1.5,300,'k-*')
% end
xlim([0 3])
ylim([0 500])
title({'Beta burst durations' ,'during S and W states, STN+'})
ylabel('beta burst duration (ms)')
xticklabels({'','S','W',''})
set(gca,'FontSize',12)
hold on;
ax2=subplot(2,3,2);
for i=1:length(filenames)
    if ~isempty(BBsPlus_ind{i}) && ~isempty(BBwPlus_ind{i})
%         scatter(ones(1,length(BBsPlus_ind{i}(:,2))),BBsPlus_ind{i}(:,2)); hold on; %scatter(1,mean(BBs(:,2)),'MarkerFaceColor','r'); hold on;
%         scatter(2*ones(1,length(BBwPlus_ind{i}(:,2))),BBwPlus_ind{i}(:,2)); hold on; %scatter(2,mean(BBw(:,2)),'MarkerFaceColor','r');
        plot([1,2],[mean(BBsPlus_ind{i}(:,2)),mean(BBwPlus_ind{i}(:,2))]); hold on
    end
end
    plot([1,2],[mean(BBsPlus(:,2)),mean(BBwPlus(:,2))],'r-*','Linewidth',1); hold on

% if pvalp(2)<0.06
%     plot(1.5,1.5,'k-*')
% end
xlim([0 3])
ylim([0 4])
title({'Beta burst amplitudes','during S and W states, STN+'})
ylabel('beta burst amplitude (a.u.)')
xticklabels({'','S','W',''})
set(gca,'FontSize',12)


ax3=subplot(2,3,4);
for i=1:length(filenames)
%     scatter(ones(1,length(BBsMinus_ind{i}(:,1))),BBsMinus_ind{i}(:,1)); hold on; %scatter(1,mean(BBs(:,1)),'MarkerFaceColor','r'); hold on;
%     scatter(2*ones(1,length(BBwMinus_ind{i}(:,1))),BBwMinus_ind{i}(:,1)); hold on; %scatter(2,mean(BBw(:,1)),'MarkerFaceColor','r');
    plot([1,2],[mean(BBsMinus_ind{i}(:,1)),mean(BBwMinus_ind{i}(:,1))]); hold on
end
    plot([1,2],[mean(BBsMinus(:,1)),mean(BBwMinus(:,1))],'r-*','LineWidth',1); hold on

% if pvalm(1)<0.06
%     plot(1.5,300,'k-*')
% end
xlim([0 3])
ylim([0 500])
title({'Beta burst durations','during S and W states, STN-'})
ylabel('beta burst duration (ms)')
xticklabels({'','S','W',''})
set(gca,'FontSize',12)
hold on;
ax4=subplot(2,3,5);
for i=1:length(filenames)
%     scatter(ones(1,length(BBsMinus_ind{i}(:,2))),BBsMinus_ind{i}(:,2)); hold on; %scatter(1,mean(BBs(:,2)),'MarkerFaceColor','r'); hold on;
%     scatter(2*ones(1,length(BBwMinus_ind{i}(:,2))),BBwMinus_ind{i}(:,2)); hold on; %scatter(2,mean(BBw(:,2)),'MarkerFaceColor','r');
    plot([1,2],[mean(BBsMinus_ind{i}(:,2)),mean(BBwMinus_ind{i}(:,2))]); hold on
end
    plot([1,2],[mean(BBsMinus(:,2)),mean(BBwMinus(:,2))],'r-*','LineWidth',1); hold on

% if pvalm(2)<0.06
%     plot(1.5,1.5,'k-*')
% end
xlim([0 3])
ylim([0 4])
title({'Beta burst amplitudes', 'during S and W states, STN-'})
ylabel('beta burst amplitude (a.u.)')
xticklabels({'','S','W',''})
set(gca,'FontSize',12)

BBr_s_plus_all=[]; BBr_w_plus_all=[];
BBr_s_minus_all=[]; BBr_w_minus_all=[];

for i=1:8
    if i==1&&4&&5&&7&&8
    BBr_s_minus{i} = nonzeros(BB_R_left(i,1,:));
    BBr_w_minus{i} = nonzeros(BB_R_left(i,2,:));
    BBr_s_plus{i} = nonzeros(BB_R_right(i,1,:));
    BBr_w_plus{i} = nonzeros(BB_R_right(i,2,:));
    else
    BBr_s_minus{i} = nonzeros(BB_R_right(i,1,:));
    BBr_w_minus{i} = nonzeros(BB_R_right(i,2,:));   
    BBr_s_plus{i} = nonzeros(BB_R_left(i,1,:));
    BBr_w_plus{i} = nonzeros(BB_R_left(i,2,:));
    end
    BBr_s_plus_all=[BBr_s_plus_all;BBr_s_plus{i}(:)];
    BBr_s_minus_all=[BBr_s_minus_all;BBr_s_minus{i}(:)];
    BBr_w_plus_all=[BBr_w_plus_all;BBr_w_plus{i}(:)];
    BBr_w_minus_all=[BBr_w_minus_all;BBr_s_plus{i}(:)];
end

[hxp,pxp]=ttest2(BBr_s_plus_all,BBr_w_plus_all);
[hxm,pxm]=ttest2(BBr_s_minus_all,BBr_w_minus_all);

ax2=subplot(2,3,3);
%rate for stn+
for i=1:length(filenames)
    % scatter(ones(1,length(BBsMinus_ind{i}(:,2))),BBsMinus_ind{i}(:,2)); hold on; %scatter(1,mean(BBs(:,2)),'MarkerFaceColor','r'); hold on;
    % scatter(2*ones(1,length(BBwMinus_ind{i}(:,2))),BBwMinus_ind{i}(:,2)); hold on; %scatter(2,mean(BBw(:,2)),'MarkerFaceColor','r');
    mBBrSplus(i) = mean(BBr_s_plus{i}(:)); mBBrWplus(i)=mean(BBr_w_plus{i}(:));
plot([1,2],[mBBrSplus(i),mBBrWplus(i)]); hold on
end
    plot([1,2],[mean(mBBrSplus),mean(mBBrWplus)],'r-*','LineWidth',1); hold on

% if pxp<0.05
%     plot(1.5,1.5,'k-*')
% end
xlim([0 3])
ylim([0 4])
title({'Beta burst rates', 'during S and W states, STN+'})
ylabel('beta burst rate (Hz)')
xticklabels({'','S','W',''})
set(gca,'FontSize',12)


ax2=subplot(2,3,6);
%rate for stn-
for i=1:length(filenames)
%     scatter(ones(1,length(BBsMinus_ind{i}(:,2))),BBsMinus_ind{i}(:,2)); hold on; %scatter(1,mean(BBs(:,2)),'MarkerFaceColor','r'); hold on;
%     scatter(2*ones(1,length(BBwMinus_ind{i}(:,2))),BBwMinus_ind{i}(:,2)); hold on; %scatter(2,mean(BBw(:,2)),'MarkerFaceColor','r');
    mBBrSminus(i) = mean(BBr_s_minus{i}(:)); mBBrWminus(i)=mean(BBr_w_minus{i}(:));
plot([1,2],[mBBrSminus(i),mBBrWminus(i)]); hold on
end
    plot([1,2],[mean(mBBrSminus),mean(mBBrWminus)],'r-*','LineWidth',1); hold on

% if pxm<0.05
%     plot(1.5,1.5,'k-*')
% end
xlim([0 3])
ylim([0 4])
title({'Beta burst rates', 'during S and W states, STN-'})
ylabel('beta burst rate (Hz)')
xticklabels({'','S','W',''})
set(gca,'FontSize',12)
% saveas(gca,[savingpath,'BetaBurst_STNgroup_All_w_Indiv'],'fig')
% saveas(gca,[savingpath,'BetaBurst_STNgroup_All_w_Indiv'],'jpg')
% close 

