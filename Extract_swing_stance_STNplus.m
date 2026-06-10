clear
%%%P# WUE  -  +
%  1  02   L  R
%  2  03   R  L
%  3  04   R  L
%  4  06   L  R
%  5  07   L  R
%  6  09   R  L
%  7  10   L  R
%  8  11   L  R
Fs= 400; fn=Fs/2; Ts=1/Fs;
readingpath= '/Users/amirali/Desktop/PD_Gait_SW/CleanedEEG/';
lfpFolder=  '/Users/amirali/Desktop/PD_Gait_SW/CleanedEEG/Heel_to_Toe/EEG_LFP_EMG_ECG_KIN/separate_trials_cleaned/';
files=dir([readingpath,'/*.mat']);
filenames={files.name};
lfps=dir([lfpFolder,'/*.mat']);
lfpnames={lfps.name};

%dseign a bandpass filter for 5-40 Hz
dfil3=fdesign.bandpass('Fst1,Fp1,Fp2,Fst2,Ast1,Ap,Ast2',5/fn,7/fn,38/fn,40/fn,60,1,60);
Hd3=design(dfil3,'butter');
%threshold for defining beta bursts
thr=1;   %for Canessa method of bb calculations
pctl=75; %for Tinkhauser method of bb calculations

bbd_swing_all=[]; bbd_stance_all=[];
bba_swing_all=[]; bba_stance_all=[];
for np= [1,3:length(filenames)]
    disp(['Patient #',num2str(np)])
    load([readingpath,filenames{np}]);

    for nt=1:length(Evtwalk{1,1})
        %%for STN+ (note that the foot side should be the opposite of the STN side)
        if np==1 && 4 && 5 && 7 && 8
            foot='sx'; stn=2;
        else
            foot='dx'; stn=1;
        end
        labelnum = find(cellfun(@(x)~isempty(x),strfind({Evtwalk{1,1}{1,nt}.label},['toe_off_',foot])));
        toeTimes = Evtwalk{1,1}{1,nt}(labelnum).times;
        toeSamples = toeTimes*Fs;
        labelnum = find(cellfun(@(x)~isempty(x),strfind({Evtwalk{1,1}{1,nt}.label},['heel_contact_',foot])));
        heelTimes= Evtwalk{1,1}{1,nt}(labelnum).times;
        heelSamples= heelTimes*Fs;
        load([lfpFolder,lfpnames{np}]);
        lfp = lfp_cleaned{stn,2,nt};

        disp(['Trial #',num2str(nt)])

        if length(heelTimes)>length(toeTimes)
            heelTimes=heelTimes(1:length(toeTimes));
            heelSamples=heelSamples(1:length(toeTimes));
        elseif length(heelTimes)<length(toeTimes)
            toeTimes=toeTimes(1:length(heelTimes));
            toeSamples=toeSamples(1:length(heelTimes));
        end

        if heelTimes < toeTimes
            totalLength=toeSamples(end)-heelSamples(1);
            if length(lfp)>totalLength
                LengthDiff=length(lfp)-totalLength;
                lfp= lfp((LengthDiff/2)+1:end-(LengthDiff/2));
            end

            [burst_envelope, power, rwvl] = waveletTransform(lfp, Fs, Hd3);
            lfpWavelet{np,nt} = burst_envelope';

            stance_periods{np,nt} = (toeTimes-heelTimes);
            for i=1:length(heelTimes)-1
                swing_periods{np,nt}(i)  = (heelTimes(i+1)-toeTimes(i));
            end
            stance_samples{np,nt} = (toeSamples-heelSamples);
            for i=1:length(heelTimes)-1
                swing_samples{np,nt}(i)  = (heelSamples(i+1)-toeSamples(i));
            end

            HTlfpDiff=totalLength-numel(lfpWavelet{np,nt});
            toIgnore= swing_samples{np,nt}(1)+stance_samples{np,nt}(1);
            if HTlfpDiff < toIgnore
                lfpWavelet{np,nt}= lfpWavelet{np,nt}(toIgnore-HTlfpDiff+1:end);

                %Now reduce the number of stance and swing samples by one:
                swing_samples_cut{np,nt}=swing_samples{np,nt}(2:end);
                stance_samples_cut{np,nt}=stance_samples{np,nt}(2:end);

                if ~isempty(swing_samples_cut{np,nt})
                    stance_section{1}=1:stance_samples_cut{np,nt}(1);
                    swing_section{1}=stance_section{1}(end)+1:stance_section{1}(end)+swing_samples_cut{np,nt}(1);
                    if numel(swing_samples{np,nt})>=2
                        for m=2:length(stance_samples_cut{np,nt})-1
                            stance_section{m}=swing_section{m-1}(end)+1:swing_section{m-1}(end)+stance_samples_cut{np,nt}(m);
                            swing_section{m}=stance_section{m}(end)+1:stance_section{m}(end)+swing_samples_cut{np,nt}(m);
                        end
                    end
                end
                %to cut the lfp wavelet based on stance moments
                for k=1:length(swing_samples_cut{np,nt})

                    lfpWaveletSwing{np,nt,k}=lfpWavelet{np,nt}(swing_section{k});
                    %%Canessa method: needs burst_analysis.m
                    %[bdur,bamp]=burst_analysis(lfpWaveletSwing{np,nt,k},Fs,thr);
                    %bbd_swing{np,nt,k}=bdur;

                    %%Tinkhauser method: needs intersections.m
                    tvec=Ts:Ts:length(lfpWaveletSwing{np,nt,k})*Ts;
                    [bdur, bamp] = burst_analysis_tink(lfpWaveletSwing{np,nt,k},pctl,Fs,tvec);
                    bbd_swing{np,nt,k}=bdur;
                end
                %to cut the lfp wavelet based on swing moments
                for k=1:length(stance_samples_cut{np,nt})-1
                    lfpWaveletStance{np,nt,k}=lfpWavelet{np,nt}(stance_section{k});

                    %%Canessa method: needs burst_analysis.m
                    %[bdur,bamp]=burst_analysis(lfpWaveletStance{np,nt,k},Fs,thr);
                    %bbd_stance{np,nt,k}=bdur;

                    %%Tinkhauser method: needs intersections.m
                    tvec=Ts:Ts:length(lfpWaveletStance{np,nt,k})*Ts;
                    [bdur, bamp] = burst_analysis_tink(lfpWaveletStance{np,nt,k},pctl,Fs,tvec);
                    bbd_stance{np,nt,k}=bdur;
                end
                if ~isempty(k)
                    if ~isempty(bbd_swing{np,nt,k})
                        bbd_swing_all = [bbd_swing_all; bbd_swing{np,nt,k}{1,1}];
                    end
                    if ~isempty(bbd_stance{np,nt,k})
                        bbd_stance_all = [bbd_stance_all; bbd_stance{np,nt,k}{1,1}];
                    end
                end
            end
        elseif heelTimes > toeTimes
            totalLength=heelSamples(end)-toeSamples(1);
            if length(lfp)>totalLength
                LengthDiff=length(lfp)-totalLength;
                lfp= lfp((LengthDiff/2)+1:end-(LengthDiff/2));
            end

            [burst_envelope, power, rwvl] = waveletTransform(lfp, Fs, Hd3);
            lfpWavelet{np,nt} = burst_envelope';
            tvec=Ts:Ts:length(rwvl)*Ts;

            swing_periods{np,nt} = (heelTimes-toeTimes);
            for i=1:length(heelTimes)-1
                stance_periods{np,nt}(i)  = (toeTimes(i+1)-heelTimes(i));
            end
            swing_samples{np,nt} = (heelSamples-toeSamples);
            for i=1:length(heelSamples)-1
                stance_samples{np,nt}(i)  = (toeSamples(i+1)-heelSamples(i));
            end
            %to cut the lfp wavelet based on stance moments
            HTlfpDiff=totalLength-numel(lfpWavelet{np,nt});
            toIgnore= swing_samples{np,nt}(1)+stance_samples{np,nt}(1);
            if HTlfpDiff < toIgnore
                lfpWavelet{np,nt}= lfpWavelet{np,nt}(toIgnore-HTlfpDiff+1:end);

                %Now reduce the number of stance and swing samples by one:
                swing_samples_cut{np,nt}=swing_samples{np,nt}(2:end);
                stance_samples_cut{np,nt}=stance_samples{np,nt}(2:end);
                if ~isempty(stance_samples_cut{np,nt})
                    swing_section{1}=1:swing_samples_cut{np,nt}(1);
                    stance_section{1}=swing_section{1}(end)+1:swing_section{1}(end)+stance_samples_cut{np,nt}(1);
                    if numel(stance_samples{np,nt})>=2
                        for m=2:length(swing_samples_cut{np,nt})-1
                            swing_section{m}=stance_section{m-1}(end)+1:stance_section{m-1}(end)+swing_samples_cut{np,nt}(m);
                            stance_section{m}=swing_section{m}(end)+1:swing_section{m}(end)+stance_samples_cut{np,nt}(m);
                        end
                    end
                end
                for k=1:length(stance_samples_cut{np,nt})
                    lfpWaveletStance{np,nt,k}=lfpWavelet{np,nt}(stance_section{k});

                    %%Canessa method: needs burst_analysis.m
                    %[bdur,bamp]=burst_analysis(lfpWaveletStance{np,nt,k},Fs,thr);
                    %bbd_stance{np,nt,k}=bdur;

                    %%Tinkhauser method: needs intersections.m
                    tvec=Ts:Ts:length(lfpWaveletStance{np,nt,k})*Ts;
                    [bdur, bamp] = burst_analysis_tink(lfpWaveletStance{np,nt,k},pctl,Fs,tvec);
                    bbd_stance{np,nt,k}=bdur;
                end
                %to cut the lfp wavelet based on swing moments
                for k=1:length(swing_samples_cut{np,nt})-1
                    lfpWaveletSwing{np,nt,k}=lfpWavelet{np,nt}(swing_section{k});

                    %%Canessa method: needs burst_analysis.m
                    %[bdur,bamp]=burst_analysis(lfpWaveletSwing{np,nt,k},Fs,thr);
                    %bbd_swing{np,nt,k}=bdur;

                    %%Tinkhauser method: needs intersections.m
                    tvec=Ts:Ts:length(lfpWaveletSwing{np,nt,k})*Ts;
                    [bdur, bamp] = burst_analysis_tink(lfpWaveletSwing{np,nt,k},pctl,Fs,tvec);
                    bbd_swing{np,nt,k}=bdur;
                end
                if ~isempty(k)
                    if ~isempty(bbd_swing{np,nt,k})
                        bbd_swing_all = [bbd_swing_all; bbd_swing{np,nt,k}{1,1}];
                    end
                    if ~isempty(bbd_stance{np,nt,k})
                        bbd_stance_all = [bbd_stance_all; bbd_stance{np,nt,k}{1,1}];
                    end
                end
            end
        end
    end
end

% % np=1; nt=1;
% figure; plot(lfpWavelet{np,nt},'LineWidth',1.5); hold on
% for m=1:numel(stance_samples_cut{np,nt})-1
%         plot(stance_section{m},lfpWaveletStance{np,nt,m},'LineWidth',1.5); hold on
%         plot(swing_section{m},lfpWaveletSwing{np,nt,m},'LineWidth',1.5); hold on
% end


bbd_stance_allll=bbd_stance_all(bbd_stance_all~=0);
bbd_swing_allll=bbd_swing_all(bbd_swing_all~=0);
[h,p]=ttest2(bbd_stance_allll,bbd_swing_allll)

% save('swing_stance_BBds_stnPlus.mat','bbd_stance_allll','bbd_swing_allll')