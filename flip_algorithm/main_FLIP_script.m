
% path = '\your\directory\';
% file = 'data.mat';

clear all;
close all;
clc;

% NOTE: fieldtrip package is required for code
% https://www.fieldtriptoolbox.org/download/
% https://www.fieldtriptoolbox.org/faq/should_i_add_fieldtrip_with_all_subdirectories_to_my_matlab_path/

addpath('C:\Users\Anikó\AppData\Roaming\MathWorks\MATLAB Add-Ons\Collections\FieldTrip');
ft_defaults;
global ft_default
ft_default.showcallinfo = 'no';
ft_default.trackusage = 'no';
ft_warning off;


%% =========================================================
% Select probe type
%% =========================================================
probeType = 'neuropixels';
%probeType = 'thumbtack';

%% =========================================================
% Load data
%% =========================================================
switch lower(probeType)
   % -------------------------------------------------------
   % Thumbtack
   % -------------------------------------------------------
   case 'thumbtack'
       [file, path] = uigetfile('*.mat', 'Select thumbtack LFP file');
       if isequal(file,0)
           error('No file selected.');
       end

       data = load(fullfile(path,file));
       lfpdata = double(data.lfpdata);
       fs = 2000; % sampling frequency for thumbtack

       %probe geometry
       nContacts = 24;
       contactSpacing = 150;  % um
       depths = (0:nContacts-1)' * contactSpacing;
       laminaraxis = 0:0.15:3.45;

   % -------------------------------------------------------
   % NEUROPIXELS
   % -------------------------------------------------------
   case 'neuropixels'
       [file, path] = uigetfile('*.mat', 'Select DryadRealignedLFP file');
       if isequal(file,0)
           error('No file selected.');
       end

       data = load(fullfile(path,file));
       cleanData    = double(data.cleanData);
       fs           = data.cleanDataFS; %sampling frequency
       xcoords      = data.xcoords(:);
       ycoords      = data.ycoords(:);

       % transponate matrix if it is neccessary
       if size(cleanData, 1) ~= length(xcoords)
           cleanData = cleanData';
       end

       % probe tip: set to 0 um
       ycoords = ycoords - min(ycoords);

       % available Neuropixels physical columns
       allX = unique(xcoords);
       disp('Available X coordinates:');
       disp(allX');

       % Long column settings
       longColumn  = false;
       longCols    = [allX(2), allX(3)];      % physical columns from the middle section of the probe
       depthRange  = [1000, 5500];  % 

       if longColumn
           validMask = ismember(xcoords, longCols) & (ycoords >= depthRange(1)) & (ycoords <= depthRange(2));
           channels = find(validMask);
       else
           % only one of the physical column 
           selectedX = allX(1);
           channels = find(xcoords == selectedX);
       end

       % remove outside-probe channels
       if isfield(data, 'outsideProbe')
            outsideProbe = logical(data.outsideProbe);
            if size(outsideProbe, 1) ~= length(xcoords), outsideProbe = outsideProbe'; end
            badFrac = mean(outsideProbe, 2);
            channels = channels(badFrac(channels) <= 0.1);
        end

       % sort according to depth (bottom -> top)
       [~, sortIdx] = sort(ycoords(channels), 'ascend');
       channels = channels(sortIdx);
       depths = ycoords(channels);

       lfpdata = cleanData(channels, :);

       laminaraxis = (depths - depths(1))' / 1000; %mm

       fprintf('Selected channels: %d\n', size(lfpdata, 1));
       fprintf('Actual depth span: %.1f - %.1f um\n', depths(1), depths(end));
       fprintf('Vertical spacing (dz): %.1f um\n', median(diff(depths)));
       fprintf('Sampling frequency: %.1f Hz\n', fs);
end


%% =========================================================
%  Continuous LFP transformation to 2.5-second trials
%% =========================================================
trialLengthSec = 2.5;
trialLength = round(trialLengthSec * fs);
nChannels = size(lfpdata,1);
nSamples = size(lfpdata,2);
nTrials = floor(nSamples / trialLength);
lfp1 = zeros(nChannels,trialLength,nTrials);

for t = 1:nTrials
   idx1 = (t-1)*trialLength + 1;
   idx2 = t*trialLength;
   lfp1(:,:,t) = lfpdata(:,idx1:idx2);
end
disp('LFP after segmentation:');
disp(size(lfp1));

[relpow1, nonnormpow1] = relpow_from_rawLFP(lfp1,fs);


freqaxis = 1:100; %frequencies of interest
setfreqbool = 1;
lowfreqrange = [10 13];
highfreqrange = [85 95];

FLIPAnalysis( nonnormpow1, laminaraxis, freqaxis, setfreqbool, lowfreqrange, highfreqrange);


%ploting lfp relative power heatmapmap
figure;
imagesc(freqaxis, depths / 1000, relpow1);
set(gca, 'YDir', 'normal');%mm
xlim([freqaxis(1) freqaxis(end)]);
ylim([depths(1)/1000 depths(end)/1000]);
xlabel('Frequency (Hz)');
ylabel('Depth from probe tip (mm)');
title('Patient 1');
cb = colorbar;
caxis([0.3 1]);
ylabel(cb, 'Relative power');


function [relpow,nonnormpow] = relpow_from_rawLFP(lfp,fs)
% lfp should be in format nchans x trialtime x ntrials
% require fieldtrip toolbox

foi = 1:100; % frequencies of interest
nchannels = size(lfp, 1); 
ntrialtime =  size(lfp, 2);
ntrials = size(lfp, 3); 

dataLFP = [];
for t = 1:ntrials
   dataLFP.time{t,1} = (0:ntrialtime-1)/fs;
   dataLFP.trial{t,1} = zeros(nchannels, ntrialtime); %nchannels x ntrialtime
   dataLFP.trial{t,1} = lfp(:, :, t);
end

dataLFP.fsample = fs;%sampling frequency
dataLFP.label = {};

%make each channel unique
for c = 1:nchannels
   dataLFP.label{c} = ['ch' num2str(c)];
end

dataLFP.trialinfo = zeros(ntrials, 1);
dataLFP.trialinfo(:, 1) = 1:ntrials;

%using fieldtrip toolbox for frequency analysis
cfg = [];
cfg.method = 'mtmfft';
cfg.taper      = 'dpss';     
cfg.tapsmofrq  = 2;
cfg.output = 'pow';
cfg.keeptrials = 'yes';
cfg.foi = foi;
cfg.pad = 'nextpow2';
pow = ft_freqanalysis(cfg, dataLFP);

%store power results
meanpow = squeeze(mean(pow.powspctrm,1));
disp('meanpow size:');
disp(size(meanpow));
nonnormpow = meanpow;
relpow = meanpow ./ max(meanpow,[],1);
end
