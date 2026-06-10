
function [burst_dur,burst_amp,burst_thr] = burst_analysis(burst_env,Fs,thr)

%burst_env: matrix Ch x time x trial x freq with the envelope of a wavelet transform
%Fs: data sample rate
%thr: threshold for burst detection (from line 16 to line 28 there is a method to compute the threshold based on tha maximum of the correlation between the number of burst and the mean amplitude)

burst_mean = nanmean((nanmean(burst_env,2)),3);
burst_std = (nanstd(burst_env,[],2));
burst_env = bsxfun(@rdivide,bsxfun(@minus,burst_env,0*burst_mean),burst_mean)-1;


for ifreq = 1:size(burst_env,4)
    for ich = 1:size(burst_env,1)
        
%         thr = .5:.1:3;
%         for ithr = 1:length(thr)
%             mask_walk = burst_env(ich,:,:,ifreq) >= thr(ithr);
%             burst_up_down = diff(mask_walk,1,2);
%             num_burst = 0.5*( squeeze(sum(burst_up_down==1,2)) + squeeze(sum(burst_up_down==-1,2)));
%             mean_amp = squeeze(mean(burst_env(ich,:,:,ifreq),2));
%             
% %             [r] = corrcoef([num_burst mean_amp]);
%             r = corr([num_burst mean_amp]);
%             correlation(ithr) = r(1,2);
%         end
%         
%         [val,idx] = max((correlation));
%         thr = thr(idx)';

        burst_dur{ich,ifreq} = [];
        burst_amp{ich,ifreq} = [];
        burst_thr(ich,ifreq,:) = thr;
        
        data = squeeze(burst_env((ich),:,:,ifreq));
        data = data(:);
        df_burst_env = diff(data);
        
        peak_burst_env = (df_burst_env(1:end-1)>0 & df_burst_env(2:end)<0) & (data(2:end-1)>=thr);
        min_burst_env = data(1:end-1).*data(2:end)<=0;
        
        [peak] = find(peak_burst_env)'+1;
        [trough] = find(min_burst_env)'+1;
        
        [~,peak_idx_sort] = sort(data(peak));
        peak = peak(peak_idx_sort);
        
        if ~isempty(peak)
            for jj = 1:length(peak)
                try
                    pp = [find((trough-peak(jj))<0,1,'last') find((trough-peak(jj))>0,1,'first')];
                    pp = (trough(pp));
                    range = (pp(1)-1):(pp(2)+1);
                    tmp=data(range)-0.5*data(peak(jj));
                    lim = find(tmp(1:end-1).*tmp(2:end)<=0);
                    pp = [find((lim-(peak(jj)-range(1)+1))<0,1,'last') find((lim-(peak(jj)-range(1)+1))>0,1,'first')];
                    lim = (lim(pp));
                    dur = diff(lim)/Fs*1000;
                    burst_dur{ich,ifreq} = cat(1,burst_dur{ich,ifreq},dur);
                    burst_amp{ich,ifreq} = cat(1,burst_amp{ich,ifreq},nanmean(tmp(lim(1):lim(2))+0.5*data(peak(jj))));
                    
                    if(any((peak<range(lim(2))&peak>peak(jj))|(peak>range(lim(1))&peak<peak(jj))))
                        peak((peak<range(lim(2))&peak>peak(jj))|(peak>range(lim(1))&peak<peak(jj))) = [];
                    end
                end
            end
        end
    end
end