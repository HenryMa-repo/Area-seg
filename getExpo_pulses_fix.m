function [stimsynind,expo_syncs,sD, pp_idx, DO_bID, n_states, rew_idx] = getExpo_pulses_fix(expo_data, fixOn, rew,stimafter,fixstart,method)
% Extracts the expo structure, blocks with sync and rewarded ccurences
% Input: 
% Expo data (the structure that comes out of the expo reader
% fixOn: slot name for fixation on (ususally "FixationOn")
% rew: slot name for reward (ususally "Reward")
%
% Output: 
% sD: int: number of syncs between reard and fixation on
% pp_idx: boolean array, true if this event has a sync pulse or is a matrix entry (need for stim info)
% DO_bID: BlockIds with a pulse
% n_states: number of slopts beween reward and fixation on
% rew_idx: events that are rewards (indices)
% rew_syncs: which of the syncs are rewards
    
    matrix_start = expo_data.matrix.MatrixBaseID;
    n_matrix = expo_data.matrix.NumOfBlocks;
    has_DO = false(matrix_start,1);
    
    %find all Blocks with a digital output (Block 1 to matrix start)
    for b = 1:matrix_start
names      = expo_data.blocks.routines{1,b}.Names;
paramsRow  = expo_data.blocks.routines{1,b}.Params(1,:);
maskName   = strcmp(names, 'Digital Output');
maskEvalue = cellfun(@(p) p.Evalues{1}==1, paramsRow);  %Heng, here not only detect digital output, but also need be sure this is for line1(pulse), ...
% not for other uses, for example, line2 is for reward equipment
idx = find(maskName & maskEvalue);        
        % idx = find(strcmp(expo_data.blocks.routines{1,b}.Names, 'Digital Output'));
        if ~isempty(idx)
           has_DO(b) = true;
           fprintf('Found DO in block %s\n', expo_data.blocks.Names{1,b})
        end
    end
    
    DO_bID = find(has_DO)-1; % get block IDs with pulse
    m_counter = 0;
    % check if the matrix has DOs
    for b = matrix_start+1:matrix_start+n_matrix
names      = expo_data.blocks.routines{1,b}.Names;
paramsRow  = expo_data.blocks.routines{1,b}.Params(1,:);
maskName   = strcmp(names, 'Digital Output');
maskEvalue = cellfun(@(p) p.Evalues{1}==1, paramsRow);  %Heng, here not only detect digital output, but also need be sure this is for line1(pulse), ...
% not for other uses, for example, line2 is for reward equipment
idx = find(maskName & maskEvalue);    
        if ~isempty(idx)
           m_counter = m_counter+1;
           mDO = true; 
        end
    end
    fprintf('Found DO in %i of %i MATRIX entries\n\n', m_counter, n_matrix)
    
    % find all Rewards and compute how many DO we have in a
    % sucessfull trial
    
    %find the first reward
    tempi = strcmp(expo_data.blocks.Names,rew);% Index column with reward names
    reward_blockID = expo_data.blocks.IDs(tempi); % find block ID of Reward (should be find(tempi)-1)
    rew_idx = find((expo_data.passes.BlockIDs==reward_blockID)); % find all occurences of reward (completed trials)
    fprintf('Found %i finished trials\n', size(rew_idx,2)); 
    tempi = strcmp(expo_data.blocks.Names,fixOn);% Index column with reward names
    fixOn_ID = expo_data.blocks.IDs(tempi); % find block ID of Fixation on (should be find(tempi)-1)
        tempi = strcmp(expo_data.blocks.Names,fixstart);% Index column with reward names
    fixstart = expo_data.blocks.IDs(tempi); % find block ID of Fixation on (should be find(tempi)-1)
    
    % find number of stlots between reward and fixation on
    for n_states = 1:rew_idx(1)
        if expo_data.passes.BlockIDs(rew_idx(1)-n_states)==fixOn_ID
            break;
        end
    end
    
    % show which states are between reward and fixation on and whether they have a DO
    fprintf('\n %s States beween %s and %s\n', num2str(n_states),fixOn, rew);
    sD = 0;
    
    for i = n_states:-1:0
        bID = expo_data.passes.BlockIDs(rew_idx(1)-i);
        if bID >= matrix_start
            blockName = 'MATRIX';
            fprintf('State: %s\t\tblockID: %i\thas DO: %i\n', blockName, bID, mDO)
            sD= sD+mDO;
        else
            blockName = expo_data.blocks.Names{1,bID+1};
            fprintf('State: %s\t\tblockID: %i\thas DO: %i\n', blockName, bID, has_DO(bID+1));
            sD= sD+has_DO(bID+1);
        end
    end
    fprintf('Found %i states beween %s and %s\n', n_states, fixOn, rew); 
    fprintf('Found %i states beween %s and %s with DO \n', sD, fixOn, rew); 
    
    
  
    % get all passes where a pulse was sent
    pp_idx = ismember(expo_data.passes.BlockIDs, find(has_DO)-1) | expo_data.passes.BlockIDs>=matrix_start;
    % need to fixate for at least 10 ms
    % pp_idx = pp_idx & (expo_data.passes.EndTimes-expo_data.passes.StartTimes)>=10;
    rew_synchs = find(expo_data.passes.BlockIDs(pp_idx)==reward_blockID); % pulse indices that have a synch
    
    expo_syncs =  expo_data.passes.StartTimes(pp_idx);   
    % get the number of pulses that were actually sent between reward and Fixation on. This can be different to what 
    % was extracted earlier if a slot is shorter than 10 ms (100Hz refresh rate)
    blockIDs = expo_data.passes.BlockIDs(pp_idx);
     for sD = rew_synchs(1):-1:1
        if blockIDs(sD) ==fixstart
            break;
        end
     end
     sD = rew_synchs(1)-sD+1;
     fprintf('Corrected sD to %i states beween %s and %s with DO \n', sD, fixOn, rew);


if method==1 %all correct seeing stims
     tempi = strcmp(expo_data.blocks.Names,stimafter);% Index column with stim after names
     stimafter_blockID = expo_data.blocks.IDs(tempi); % find block ID of  stim after (should be find(tempi)-1)
     stimaftersynchs = find(expo_data.passes.BlockIDs(pp_idx)==stimafter_blockID); % pulse indices that have a synch
     stimsynind=[stimaftersynchs-1, rew_synchs-1];%previous is stim,and it is correct stim
   
elseif method==2 %only reward
    matrix_indx=[];
    for idx = rew_synchs(1):-1:(rew_synchs(1)-sD+1)
        if blockIDs(idx) >= matrix_start %find stim idx(matrix) before reward
            matrix_indx=cat(1,matrix_indx,idx);
           
        end
    end
matrix_diffwithrew=rew_synchs(1)-matrix_indx;
stimsynind=rew_synchs-matrix_diffwithrew;
stimsynind=reshape(stimsynind,[1,size(stimsynind,1)*size(stimsynind,2)]);
end
stimsynind=sort(stimsynind);
end

