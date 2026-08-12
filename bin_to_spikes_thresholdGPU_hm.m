function [spikes] = bin_to_spikes_thresholdGPU_hm(apfn, thresh_fac,nidaqfn)
% reads in a bin-file recorded with SpikeGLX, filters is and runs a threshold detection 
% for a given MAD threshold (negative). Check threshold_detection_binGPU_lowMem() for more info
% input: 
% fn: filename (and path) of the bin file
% thresh_fac: threshold (negative) multiplier for MAD
% output:
% spikes 2d array: no of spikes  x 3 (channel, unit, timestamp) (similar to nev reader)

    assert(exist(apfn, 'file')==2, 'ap.bin file not found');
    fns = dir(apfn);
    % [spikes, syncs] = threshold_detection_binGPU_lowMem(fn, thresh_fac);

     [spikes, syncs] = threshold_detection_hm(apfn, thresh_fac,nidaqfn);
% 
% syncs=syncs(1:end-1);% heng for debug, already know this data last one is not real

    % built the final array as it comes out of nev_reader
    nevStruct = [spikes(:,1), zeros(size(spikes,1),1, 'int32'),spikes(:,2)];
    syncStruct = [ones(size(syncs,2),1).*2000,zeros(size(syncs,2),1), syncs']; % aravind made some corrections

    spikes = [nevStruct; syncStruct];
    [~, idx] = sort(spikes(:,3), 'ascend');  %insert sync in heng.
    spikes = spikes(idx,:);
end

