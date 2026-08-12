function [spikes, syncs] = threshold_detection_hm(apfn, thresh_fac,nidqfn,dataisraw)
% reads in bin file, applies highpass filters data and applies a CAR-filter
% then detects the thresholds (multiple of MAD)and returs the thresholded
% data. It uses a deadtime of 52 samples
% Important:
% 1) Maximal recording time in samples 2^31-1, which corresponds to a ~ 39h
% recording at 30000 Hz. The code checks this and throws an error if this is violated.
% 2) The code estimated the total number of events based on the pre-batch
% used for theshold computation. If this assumtion is violated and
% significantly more events are detected, the code will get significantly slower. In
% those cases use threshold_detection_datGPU(), which circumvents that
% problem at the cost of RAM
% 3) The code is written to run on a GPU
%
%  
% Input:
% fn: filename (and path) of the dat file
% thresh_fac: threshold (negative) multiplier for MAD
%
% Output:
% spikes: no of detected events x 2, int32 array, first column is channel no,
%         second column is sample point of threshold crossing.
% syncs: 1x no of syncs array with timestamps of the detected syncs
%
% based on threshold_detectiondatGPU_lowMem() for Openephys data
% 2021-09-09, AJ
% 2021-02-10, Aravind made changes: syncs are now extracted only using syncs = get_sync_from_bin(fn)
    
   
    
    
    deadtime = 52; % ripple uses 17 samples before threshold crossing as spike time, total length is 52 though
    n_chan = 385; % number of channels in bin file (Spike GLX 384 data channels + sync channel)
    fslow = 300; % cut off frequency for highpass filter
    sr = 30000; % sampling rate
    sr_nidq=25000; %nidq for sync
    d_size = sr*0.5; % batch size (currently 0.5s)
    pre_time = 2; % time in s to estimate threshold
    pre_batch = pre_time*sr; % batch size for threshold estimation
        
    [b, a] = butter(3, fslow/(sr/2), 'high'); % filter coefficients
    mad_mul = thresh_fac*1.482; % threshold for mean absolute deviation multiplied 
                          % by 1.482 to approx. RMS muliplier for gaussian noise
    
    
    % to get the duration of the file                      
    fni = dir(apfn);    
    assert(size(fni,1)==1, 'File not found');
    n_sample = floor(fni(1).bytes/2);
    n_time = floor(n_sample/n_chan);
    assert(n_time<2^31, 'Recording too long');
%     syncs_raw = zeros(n_sample,1, 'single'); 
   
        
    
     % open file
    fid = fopen(apfn, 'r');
    fseek(fid,0 , 'bof');
    

    % get thresholds
    [data, counter] = fread(fid, [n_chan pre_batch], '*int16');
    %     syncs_raw(1:pre_batch,1) = data(n_chan,:);
    data = data(1:n_chan-1,:);
    data = gpuArray(single(data)); % many GPU's are faster when using single

    data = data.'; %speeds up computations
   
    thrsh = median(data,1)+mad(data,1,1)*mad_mul; %threshold (mad is not a GPU function
   

    % run threshold detection on pre batch
    pre = zeros(deadtime-1,n_chan-1,'logical', 'gpuArray'); % padding
    [temp, pre] =threshold_detect_GPU(data, thrsh, deadtime, pre,size(data,1)); % detect the threshold
    [t,c] = find(temp); % get threshold crossings back
    n_events = size(t,1);
    mean_events = n_events/(n_chan*pre_time);
    fprintf('Found %.1f events/s/channel in pre batch\n', mean_events);
    fprintf('Press Ctrl+C to abort and change the threshold.\n');
    % estimanted number of spikes
    tot_events_est = ceil(n_time/sr*mean_events*n_chan*1.2);
    spikes = zeros(tot_events_est,2, 'int32'); % coulds als be uint32
    spikes(1:n_events,:) = int32(gather([c,t]));
    
    
    k = pre_batch+1;    
    
    % read in rest of the file in batches
    while ~feof(fid)

        % check if enough data is available
        d_size_t = min(d_size, floor((n_sample-counter)/n_chan));
        if d_size_t >0
            [data, add_count] = fread(fid, [n_chan d_size_t], '*int16');
            % syncs_raw= cat(2,syncs_raw,data(n_chan,:)); % extracting the sync channel
            data = data(1:n_chan-1,:); % removing the sync channel
            % data=double(data);
            data = gpuArray(single(data)); % many GPU's are faster when using single
            data = data.';%speeds up computations
            % data = filter_data_GPU(data, b,a); % HP filter
            [temp, pre] =threshold_detect_GPU(data, thrsh, deadtime, pre,size(data,1)); %threshold detection
            [t,c] = find(temp); % get threshold crossings back
            t = t + counter/n_chan;
            n_add = size(t,1);
            spikes(n_events+1:n_events+n_add,:) = int32(gather([c,t]));
            counter = counter+add_count; % just to make sure we read all the data
            k = k + d_size_t;
            n_events = n_events+n_add;
        else 
            break
        end

    end
    
    assert(counter==n_sample, 'Not all data was processed');
    spikes = spikes(1:n_events,:);
    % spikes are not ordered by time, which is assumed by some analysis
    % scripts
    [~, idx] = sort(spikes(:,2));
    spikes = spikes(idx,:);
    % syncs = get_syncsGLX(syncs_raw);
    syncs = get_sync_from_binhm(nidqfn,sr_nidq); % changed by aravind, now used for nidq heng

end
    

function [data, pre] = threshold_detect_GPU(data, thresh, deadtime, pre,dsize)
% computes the time points that cross a certain threshold
% ignores all crossings within 'deadtime' samples. This function run on a
% GPU
% 
% Input:
% data: time x no of chan, filtered data, gpuArray
% thresh: 1 x no of chan, thresholds for each channel, gpuArray
% deadtime: number of samples within which a second threshold crossing is
% ignored
% pre: deadtime-1 x no of channels, GPU array, logical, has the threshold
% crossings from the previous batch
% Output:
% data: time x chan, logical, gpuArray, 1 indicates a thresholdcrossing
% pre: deadtime-1 x no of channels, logical gpuArray, 1 indicates threshold crossing, 
% last deadtime-1 samples of each channel. Needed for the next batch 
% 2020-11-16, AJ
    
    % find threshold crossings
    data = data<thresh;
    data = [pre; data; zeros(size(pre),'logical', 'gpuArray')];
    % remove thresholdcrossings within deadtime
    idx = find(data);
    data(unique(idx+(1:deadtime-1)))=0;
    
    % cut data
    data= data(deadtime:end-deadtime+1,:);
    if (dsize+2)>deadtime
         pre = data(end-deadtime+2:end,:);
    else
   
    end
    
    
end



function [syncs] = get_sync_from_binhm(fn,sr_nidq)
% This file extracts the sync chanel from a bin file (ap.bin or lf.bin) recorded by spikeGLX appVersion=20201103
% The following assumptions are made:
% the data is recorded from 384 channels and the sync channel is the last channel in the recording
% input:
% fn: filename (including path) of the bin file
%
% output:
% syncs: 1x number of syncs. Sync time point is in samplepoints relative to recording onset
%

    if exist(fn, 'file')~=2
        [filename, loadpath] = uigetfile('.bin', sprintf('Please select .bin file'));
        fn = fullfile(loadpath, filename);
    end
    
    n_chan = 4; %3 x y pupil eye data analog, and one digital, digital is a package TTL which include 16 channel dig
    d_size = sr_nidq*30; % batch size
    
    % check max number of samples
    fni = dir(fn);         
    n_sample = floor(fni(1).bytes/2);
    n_time = floor(n_sample/n_chan);
    
   
    % initialize
    sync_channel = zeros(1,n_time, 'int16');
    t = 1;

    % read file
    fid = fopen(fn, 'r');
    counter = 0; % just a double check that we read everything
    fseek(fid,0 , 'bof'); % make sure it points to the beginning of the file

    while ~feof(fid)

        % last batch might be smaller
        d_size_t = min(d_size, floor((n_sample-counter)/n_chan));
        if d_size_t >0
            [data, add_count] = fread(fid, [n_chan d_size_t], '*int16');
            sync_channel(1,t:t+d_size_t-1) = bitget(data(end,:),2); %2 is expo marker, 1 is sync glx with nidq
            counter = counter+add_count; % just to check if we read all the data
            t=t+d_size_t; 
        else 
            break
        end
    end
    
    assert(counter == n_sample, 'Could not read all samples');
    
    syncs = get_syncsGLXhm(sync_channel,sr_nidq);
    
    
    
end

function [syncs] = get_syncsGLXhm(sync_channel,sr_nidq)
% function to convert the sync channel of the spike_GLX bin file into time points, 
% computes some basic statistics  on the syncs
%  
% input: sync-channel data (1 x n_sample)
% output: array with samplepoints of the rining flank of the sync-pulses 
% 09-10-2021
    % 
    % sr_nidq = 25000;
    sr_npx=30000;

    syncs = find(diff(sync_channel)>0.5);
    dur = diff(syncs);
    syncs=syncs*sr_npx/sr_nidq; %transform to npx timebase

    n_syncs_npx = max(size(syncs));
    % npx = double([mean(dur), min(dur), max(dur)])./sr_nidq*1000;
    fprintf('Assumed sampling rate nidq: %i\n', sr_nidq);
    fprintf('Assumed sampling rate NPX: %i\n', sr_npx);
    fprintf('Detected %i syncs\n', n_syncs_npx);
    % fprintf('Mean sync duration nidq %.1f ms, min  %.1f ms, max %.1f ms\n', npx);
end




 
        
    