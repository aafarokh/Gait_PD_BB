tic
clearvars
%------------------Load the data:
ICremovedPath='/Users/amirali/Desktop/PD_Gait_SW/CleanedEEG/Heel_to_Toe/EEG_LFP_EMG_ECG_KIN/separate_trials_cleaned/';
directorypath=ICremovedPath;
savingpath='/Users/amirali/Desktop/PD_Gait_SW/Results/';

Fs=400; Ts=1/Fs; fn=Fs/2; srate=Fs;

%Read the files within the directory:
files=dir([directorypath,'/*.mat']);
filenames={files.name};

%dseign a bandpass filter for 5-40 Hz
dfil3=fdesign.bandpass('Fst1,Fp1,Fp2,Fst2,Ast1,Ap,Ast2',5/fn,7/fn,38/fn,40/fn,60,1,60);
Hd3=design(dfil3,'butter');

thr=1;

BBs=[]; BBw=[]; 
for i=1:length(filenames)
    % for i=3
    filename=filenames{i}(1:end-4);
    disp(filename)
    
    load([directorypath,filenames{i}]);
    if isequal(directorypath,ICremovedPath)
        lfp=lfp_cleaned;
    end
    
    Ntr=size(lfp,3);
    
    for side=1:2
        if side==1
            sidename='Left';
            disp(sidename)
        else
            sidename='Right';
            disp(sidename)
        end
        for state=1:2
            if state==1
                disp Stand
            else
                disp Walk
            end
            countSW=0;
            for nt=1:Ntr
                if ~isempty(lfp{side,state,nt})
                    countSW=countSW+1;
                end
                Pws=zeros(2^8+1,countSW);  %store the psd for all trials depending on the state S or W
            end
            for nt=1:countSW
                if isempty(lfp{side,state,nt})
                    break
                end
                disp(['Trial #',num2str(nt)])
                t=Ts:Ts:length(lfp{side,state,nt})*Ts;
                %%Take off the mean
                lfp{side,state,nt}=lfp{side,state,nt}-mean(lfp{side,state,nt});
                %%Bandpass filter the signal from 5 to 40 Hz
                lfp{side,state,nt}= filter(Hd3,lfp{side,state,nt});
                %Compute psd
                [p0,f0]=pwelch(lfp{side,state,nt},1*Fs,Fs/2,[],Fs);
                %%compute the integral (total power as the normalization factor)
                tot_interval=find(f0>=4 & f0<95); %tot_interval=[tot_interval; find(f0>=145 & f0<400)];
                LFP_total_power=trapz(p0(tot_interval))*1e6; %to express the power in V^2
                
                %Pws(:,nt)=p0/LFP_total_power;
                Pws(:,nt)=(p0.*f0)/LFP_total_power; %To remove 1/f component
                %set beta peak by finding the max of beta power:
                brange=11:31;
                prange=Pws(brange,nt);
                [max, locmax]=max(prange);
                beta_peak=locmax+10;
                %%set beta peak by hand:
                %beta_peak=20;
                wvl=morlet_wavelet(lfp{side,state,nt},Fs,beta_peak);
                rwvl=squeeze(real(wvl(1,1,:)));
                rwvl=rwvl(~isnan(rwvl));
                tvec=Ts:Ts:length(rwvl)*Ts;
                rwvl=zscore(rwvl);
                [burst_envelope,ylo]=envelope(rwvl);
                [bdur,bamp]=burst_analysis(burst_envelope',Fs,thr);
                if state==1
                    BBs=[BBs;[bdur{1},bamp{1}]];
                elseif state==2
                    BBw=[BBw;[bdur{1},bamp{1}]];
                end
                
                clear max
                clear locmax
            end
        end
    end
end

[h,pval]=ttest2(BBs,BBw) %,'tail','right')

figure;
ax1=subplot(1,2,1);
scatter(ones(1,length(BBs(:,1))),BBs(:,1),'MarkerEdgeColor','b'); hold on; %scatter(1,mean(BBs(:,1)),'MarkerFaceColor','r'); hold on;
scatter(2*ones(1,length(BBw(:,1))),BBw(:,1),'MarkerEdgeColor','b'); hold on; %scatter(2,mean(BBw(:,1)),'MarkerFaceColor','r');
plot([1,2],[mean(BBs(:,1)),mean(BBw(:,1))],'r-*'); hold on
if pval(1)<0.06
    plot(1.5,300,'k-*')
end
xlim([0 3])
title('Beta burst duration distributions during S and W states')
ylabel('beta burst duration (ms)')
xticklabels({'','S','W',''})
set(gca,'FontSize',12)
hold on;
ax2=subplot(1,2,2);
scatter(ones(1,length(BBs(:,2))),BBs(:,2),'MarkerEdgeColor','b'); hold on; %scatter(1,mean(BBs(:,2)),'MarkerFaceColor','r'); hold on;
scatter(2*ones(1,length(BBw(:,2))),BBw(:,2),'MarkerEdgeColor','b'); hold on; %scatter(2,mean(BBw(:,2)),'MarkerFaceColor','r');
plot([1,2],[mean(BBs(:,2)),mean(BBw(:,2))],'r-*'); hold on
if pval(2)<0.06
    plot(1.5,1.5,'k-*')
end
xlim([0 3])
title('Beta burst amplitude distributions during S and W states')
ylabel('beta burst amplitude (a.u.)')
xticklabels({'','S','W',''})
set(gca,'FontSize',12)

% saveas(gca,[savingpath,'BetaBurst_varPeak'],'fig')
% saveas(gca,[savingpath,'BetaBurst_varPeak'],'jpg')
% close