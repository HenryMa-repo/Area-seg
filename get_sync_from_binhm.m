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

