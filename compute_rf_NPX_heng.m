function [output] = compute_rf_NPX_heng(expo_data,sc,channels,xPos,yPos,stimsize)
% takes the spikes and the expo file and returns the computed RF maps
% input: 
% spikes: no of events x 3, 1: channel no, 2: unit number (is ignored), 3:
% timestamp
% expo_data: expo structure as it is returned from ReadExpoXML
% 
% output:
% output (structure with the following fields
% px2Deg: scaling factor from pixels to degree
% mapno: 1: one eye mapping, 2: two eye mapping (analogous to CombineAndCalculate)
% channels: no of channels with spikes x 1. This is the channel identifier (channel number). 
% stimsize: size of presented stimulus
% rfs: structure: 1x1 for 1 eye mapping, 1x 2 for 2 eye mapping. It has the following fields:
% map: no of channels with spikes X no of y-positions X no of x-positions
% x: unique x-positions (in pixels)
% y: unique y-positions (in pixels)
% 2020-11-16


    % sc = sc(:,DO_blockIDs>=expo_data.matrix.MatrixBaseID); % only trials where a stim was presented
    
    n_ele = size(sc,1);
    px2Deg = full(expo_data.environment.Conversion.units.ConversionMatrix(6,4));
    rfs = struct();
    
    
    switch expo_data.matrix.NumOfDimensions
        % case 4
        %     % 2 eye RF
        %     fprintf('2 eye RF mapping detected\n');
        %     mapno = 2;
        %     [RFmap, unique_x1, unique_y1,  unique_x2, unique_y2] = get_RFmap2eye(sc, xPos,yPos, DO_blockIDs(DO_blockIDs>=expo_data.matrix.MatrixBaseID),n_ele);
        %     rfs(1).map = squeeze(RFmap(1,:,:,:));
        %     rfs(2).map = squeeze(RFmap(2,:,:,:));
        %     rfs(1).x = unique_x1;
        %     rfs(2).x = unique_x2;
        % 
        %     rfs(1).y = unique_y1;
        %     rfs(2).y = unique_y2;
        % 
            
        case 3
            % 1 eye RF            
            fprintf('1 eye RF mapping detected\n');
            mapno = 1;
            [RFmap, unique_x, unique_y] = get_RFmap1eye(sc, xPos,yPos,n_ele);
            rfs.map = RFmap;
            rfs.x = unique_x;
            rfs.y = unique_y;
            
        otherwise
            fprintf('error in the file\n');
            return
    end
       
    
    
    output = struct();
    output.rfs = rfs;
    output.px2Deg = px2Deg;
    output.rf_channels = channels;
    output.mapno = mapno;
    output.rfstimsize = stimsize;
        
  
end

