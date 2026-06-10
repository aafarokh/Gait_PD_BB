% clearvars
% load('/Users/amirali/Desktop/PD_Gait_SW/CleanedEEG/Heel_to_Toe/EEG_LFP_EMG_ECG_KIN/separate_trials/wue02.mat')
% Fs=400; 
% % dat = matrix of chan*sample
% dat=signals{1,1}(65,:);
function spectrum = morlet_wavelet(dat,Fs,freqoi)
width  = 10;
gwidth = 5;
% freqoi = 20;
Ts=1/Fs;
nfreqoi= length(freqoi);
time   = Ts:Ts:length(dat)*Ts;

% Set n's
[nchan,ndatsample] = size(dat);
% Set total time-length of data
dattime = ndatsample / Fs; % total time in seconds of input data
%Pad is not set, so:
pad = dattime;
postpad    = round((pad - dattime) * Fs);
endnsample = round(pad * Fs);  % total number of samples of padded data
endtime    = pad;            % total time in seconds of padded data
% Set freqboi and freqoi
freqoiinput = freqoi;
freqboi   = round(freqoi ./ (Fs ./ endnsample)) + 1; % is equivalent to: round(freqoi .* endtime) + 1;
freqboi   = unique(freqboi);
freqoi    = (freqboi-1) ./ endtime; % boi - 1 because 0 Hz is included in fourier output
% Set timeboi and timeoi
  timeboi  = 1:length(time);
  ntimeboi = length(timeboi);
  timeoi   = time;



% Creating wavelets
% expand width to array if constant width
if numel(width) == 1
    width = ones(1,nfreqoi) * width;
end
wltspctrm = cell(nfreqoi,1);
for ifreqoi = 1:nfreqoi
    dt = 1/Fs;
    sf = freqoi(ifreqoi) / width(ifreqoi);
    st = 1/(2*pi*sf);
    toi2 = -gwidth*st:dt:gwidth*st;
    A = 1/sqrt(st*sqrt(pi));
    tap = (A*exp(-toi2.^2/(2*st^2)))';
    acttapnumsmp = size(tap,1);
    taplen(ifreqoi) = acttapnumsmp;
    ins = ceil(endnsample./2) - floor(acttapnumsmp./2);
    prezer = zeros(ins,1);
    pstzer = zeros(endnsample - ((ins-1) + acttapnumsmp)-1,1);
    
    % produce angle with convention: cos must always be 1  and sin must always be centered in upgoing flank, so the centre of the wavelet (untapered) has angle = 0
    ind  = (-(acttapnumsmp-1)/2 : (acttapnumsmp-1)/2)'   .*  ((2.*pi./Fs) .* freqoi(ifreqoi));
    
    % create wavelet and fft it
    wavelet = complex(vertcat(prezer,tap.*cos(ind),pstzer), vertcat(prezer,tap.*sin(ind),pstzer));
    wltspctrm{ifreqoi} = complex(zeros(1,endnsample));
    wltspctrm{ifreqoi} = fft(wavelet,[],1)';
    
    
%     %%% debug plotting
%     figure('name',['wavelet @ ' num2str(freqoi(ifreqoi)) 'Hz' ],'NumberTitle','off');
%     subplot(2,1,1);
%     hold on;
%     plot(real(wavelet));
%     plot(imag(wavelet),'color','r');
%     legend('real','imag');
%     tline = length(wavelet)/2;
%     if mod(tline,2)==0
%         line([tline tline],[-max(abs(wavelet)) max(abs(wavelet))],'color','g','linestyle','--')
%     else
%         line([ceil(tline) ceil(tline)],[-max(abs(wavelet)) max(abs(wavelet))],'color','g','linestyle','--');
%         line([floor(tline) floor(tline)],[-max(abs(wavelet)) max(abs(wavelet))],'color','g','linestyle','--');
%     end
%     subplot(2,1,2);
%     plot(angle(wavelet),'color','g');
%     if mod(tline,2)==0
%         line([tline tline],[-pi pi],'color','r','linestyle','--')
%     else
%         line([ceil(tline) ceil(tline)],[-pi pi],'color','r','linestyle','--')
%         line([floor(tline) floor(tline)],[-pi pi],'color','r','linestyle','--')
%     end
%     %%% debug plotting

end

% Compute fft
spectrum = complex(nan(nchan,nfreqoi,ntimeboi),nan(nchan,nfreqoi,ntimeboi));
padtype='zero';
datspectrum = fft(ft_preproc_padding(dat, padtype, 0, postpad), [], 2);
for ifreqoi = 1:nfreqoi
  str = sprintf('frequency %d (%.2f Hz)', ifreqoi,freqoi(ifreqoi));
  
  [st, cws] = dbstack;
  if length(st)>1 && strcmp(st(2).name, 'ft_freqanalysis') && verbose
    % specest_convol has been called by ft_freqanalysis, meaning that ft_progress has been initialised
    ft_progress(fbopt.i./fbopt.n, ['trial %d, ',str,'\n'], fbopt.i);
  else%if verbose
    fprintf([str, '\n']);
  end

  % compute indices that will be used to extracted the requested fft output
  nsamplefreqoi    = taplen(ifreqoi);
  reqtimeboiind    = find((timeboi >=  (nsamplefreqoi ./ 2)) & (timeboi < (ndatsample - (nsamplefreqoi ./2))));
  reqtimeboi       = timeboi(reqtimeboiind);
  
  % compute datspectrum*wavelet, if there are reqtimeboi's that have data
  if ~isempty(reqtimeboi)
    dum = fftshift(ifft(datspectrum .* repmat(wltspctrm{ifreqoi},[nchan 1]), [], 2),2);
    dum = dum .* sqrt(2 ./ Fs);
    spectrum(:,ifreqoi,reqtimeboiind) = dum(:,reqtimeboi);
  end
end

end