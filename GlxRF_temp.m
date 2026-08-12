clc;clear
addpath(genpath(fullfile('.', 'expo_tools')));
addpath(genpath(fullfile('.', 'utils')));

threshold=-4;
dataisraw=1;

%% some dir
catgtExe  = 'D:\workfolder_adamlab\02_Projects\awake_codes\CatGT-win\CatGT.exe';
root_folder = 'I:\np_data';  
runName    = 'RafiL001p0120';
runind      = 1;     %  -g
probe        = 1;     % -prb
expo_folder = 'I:\expo_data';
% stimTag    = {'RFG_coarse2dg_99_4_150isi','dir12_gpl_2_200isi','MC_200_3_200isi_frame_hsp'};  % 
stimTag    = {'[RFG_coarse2dg_99_4_150isi]'};  % 

ignore_site=[14,30,191];
listStr = strjoin(arrayfun(@num2str, ignore_site, 'UniformOutput', false), ',');
chnexclParam = ['-chnexcl={',num2str(probe),';' listStr '}'];
%% concatnent dir
    q = @(s) ['"' s '"'];
    run_g       = sprintf('%s_g%d', runName, runind);
    imecStr     = sprintf('imec%d', probe);
    destDir     = fullfile(root_folder, run_g);
    % data_folder = [destDir,'\'];   

    apbin_file  = fullfile( ...
        destDir, ...
        ['catgt_' run_g], ...
        [run_g '_' imecStr], ...
        [run_g '_tcat.' imecStr '.ap.bin'] ...
    );

    nidq_file   = fullfile(destDir, [run_g '_t0.nidq.bin']);
for i=1:numel(stimTag)
    % expo_file{i}  = fullfile(expo_folder, sprintf('%s[%s].xml', run_g, stimTag{i}));
    expo_file{i}  = fullfile(expo_folder, sprintf('%s%s.xml', run_g, stimTag{i}));
end

if dataisraw==0;

   apbin_file  = fullfile( ...
        destDir, ...
        [run_g '_' imecStr], ...
        [run_g '_t0.' imecStr '.ap.bin'] ...
    );

     data_folder=[fullfile(destDir, ...
        [run_g '_' imecStr]),'\'];


    
else

    params = {
        ['-dir='  q(root_folder)]               
        ['-run='  runName]
        ['-g='    num2str(runind)]
        '-t=0,0'
        ['-prb='  num2str(probe)]
        '-prb_fld'
        '-apfilter=butter,12,300,9000'
        chnexclParam
        '-gblcar'
        '-gfix=0.40,0.10,0.02'
        '-ap'
        '-ni'
        ['-dest=' q(destDir)]                    
        '-out_prb_fld'
    };

 data_folder=[fullfile(destDir, ...
        ['catgt_' run_g], ...
        [run_g '_' imecStr]),'\'];
%% run catgt
if  isfile(apbin_file)
else
 [status, cmdout, logFile] = run_catgt(catgtExe, params);

disp(logFile)
end

end

errormethod=2; %1 is sem, other is sd

[acChan, elecID, depth] = get_channelOrder30_heng(apbin_file);
%% save config at bin file dir
SGLXMetaToCoords_heng(data_folder,[apbin_file(1:end-3) 'meta'])

[~,I]=sort(elecID);
% userorder=[2:2:384,137:2:383,1:2:135];%[2:2:384,265:2:383,1:2:263];%[1:2:383,266:2:384,2:2:264];%[1:384];%[1:2:384,2:2:384];[2:2:384,1:2:384]; %from deep to surface 1 is 0 in GLXsort,... 
% % ~snsChanMap according to 2nd number, userorder is from deep to surface, find which site in recording(acq)
userorder=flipud(I); %reorder from surface to deep

%% split spikes to diff runs
[spikes] = bin_to_spikes_thresholdGPU_hm(apbin_file, threshold,nidq_file);

for i=1:numel(expo_file)
% expo
expo_data = ReadExpoXML(expo_file{i});

%get all completed trials
[~,thistunsync,~,~] = getExpo_pulses_fix(expo_data, 'Fixation on', 'Reward','Ns fixation','fixation-start',1);

n_sync(i)=size(thistunsync,2);
 end


 %%
marker = 2000;

idx = find(spikes(:,1) == marker);

cumCounts = [0, cumsum(n_sync)]; 
shift=numel(idx)-cumCounts(end);
if cumCounts(end) > numel(idx)
    warning('Unequal number of syncs in expo and the nidq files');
end

segs = cell(1, numel(n_sync));
for k = 1:numel(n_sync)
    % if k==3
    % occStart = cumCounts(k)   + 1+shift; 
    % occEnd   = cumCounts(k+1)+shift;     
    % else
    occStart = cumCounts(k)   + 1;    
    occEnd   = cumCounts(k+1);     
    % end
    rowStart = idx(occStart);                  
    rowEnd   = idx(occEnd);                    
    segs{k}  = spikes(rowStart:rowEnd, :);          

end

spikes1=segs{1} ;

%% RF temp using
% expo
expo_data = ReadExpoXML(expo_file{1});
%get all completed trials
[stimsynind,expo_syncs,~,ppidx] = getExpo_pulses_fix(expo_data, 'Fixation on', 'Reward','Ns fixation','fixation-start',1);
% expo_syncs=expo_syncs(1:numel(dur)+1);
% stimsynind=stimsynind(stimsynind<=numel(expo_syncs));

[xPos, yPos, ~,~, stimsize] = get_RF1Gpara_hm(expo_data, stimsynind,ppidx);

[sc, dur, channels] = sort_spikes2syncs(spikes1);

%%%%%%%%
%combine
% sanity checks
[expotime,nidqtime]=run_RFsanity_checkhm(sc,dur,expo_syncs,data_folder);

%% pick stim period
sc_stim=sc(:,stimsynind);

%need check whether mark num on data is same with expo_data

output = compute_rf_NPX_heng(expo_data,sc_stim,channels,xPos,yPos,stimsize);

%%  reorder by userorder
[~, pos] = ismember(output.rf_channels, userorder);
[~, order] = sortrows(pos);

output.rfs.reordermap= output.rfs.map(order, :, :);
output.useroderchannels = output.rf_channels(order);%some userorder channel not signal, so use this

%% plot heat map
[T, M, N] = size(output.rfs.map);
nCols = ceil(sqrt(T));
nRows = ceil(T / nCols);

figure;
for t = 1:T
   
    subplot(nRows, nCols, t);

    imagesc( flipud(squeeze(output.rfs.reordermap(t,:,:))) );

    axis equal tight;
    
end

saveas(gcf, [data_folder,imecStr,'userorder_RF_results'], 'png');

RFpara = fitGaussianHeatmaps(output.rfs.reordermap, output.rfs.x, output.rfs.y, output.rfstimsize,1,data_folder);



close all