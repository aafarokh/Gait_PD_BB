function [burst_envelope, Pws, rwvl] = waveletTransform(lfp, Fs, HD)

    %%Take off the mean
    lfp=lfp-mean(lfp);
    %%Bandpass filter the signal from 5 to 40 Hz
    lfp= (filter(HD,lfp));
    %Compute psd
    [p0,f0]=pwelch(lfp,[],Fs/2,[],Fs);
    %%compute the integral (total power as the normalization factor)
    tot_interval = find(f0>=4 & f0<95); %tot_interval=[tot_interval; find(f0>=145 & f0<400)];
    LFP_total_power=trapz(p0(tot_interval))*1e6; %to express the power in V^2

    %Pws(:,nt)=p0/LFP_total_power;
    Pws=(p0.*f0)/LFP_total_power; %To remove 1/f component
    %set beta peak by finding the max of beta power:
    brange=11:31;
    prange=Pws(brange);
    [maxin, locmax]=max(prange);
    beta_peak=locmax+10;
    %%set beta peak by hand:
    %beta_peak=20;
    wvl=morlet_wavelet(lfp,Fs,beta_peak);
    rwvl=squeeze(real(wvl(1,1,:)));
    rwvl=rwvl(~isnan(rwvl));
%     tvec=Ts:Ts:length(rwvl)*Ts;
    rwvl=zscore(rwvl);
    [burst_envelope,ylo]=envelope(rwvl);
