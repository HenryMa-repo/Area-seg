function [expo_dur_time,nidq_dur_time]=run_RFsanity_checkhm(sc,dur,expo_syncs,data_folder)
% does some basic checks
% - same number of syncs
% - inter-sync-interval for expo and NPX
% - average number of events/s
% Input:
% sc: number of channels x number of trials, contains the spike count for
% each trial
% duration (in smaple points) for each trial, measured in npx data
% expo_syncs: startTimes of the expo syncs
% output: none



sr_nidq = 25000;
sr_expo = 10000;

expo_dur = diff(double(expo_syncs));
expo = [mean(expo_dur), min(expo_dur), max(expo_dur)]./sr_expo*1000;
nidq = double([mean(dur), min(dur), max(dur)])./sr_nidq*1000;
nidq_dur_time=double(dur)./sr_nidq*1000;
expo_dur_time=expo_dur./sr_expo*1000;
n_syncs_expo = size(expo_syncs,2);
n_syncs_npx = size(sc,2);

if n_syncs_expo ~= n_syncs_npx
    warning('Unequal number of syncs in expo and the nidq files');
else
%% judge whether marker correct, if so much up down mismatch, need check marker
threshold = 1;
numMismatchthre=10;


dx = diff(expo_dur_time);
dy = diff(nidq_dur_time);

dx(abs(dx) < threshold) = 0;
dy(abs(dy) < threshold) = 0;

sgnX = sign(dx);
sgnY = sign(dy)';

valid = (sgnX ~= 0) & (sgnY ~= 0);

ind = find(valid & (sgnX ~= sgnY)); %only compare sign not 0, 0may have very minor error, can not decide markers are wrong.

numMismatch = numel(ind);
fprintf(' number of mismatch for expo and nidq pulse events dur up down: %i\n', numMismatch);


if numMismatch > numMismatchthre
    warning('need check whether markers are correct');
end

end


figure
plot(expo_dur_time)
hold on
plot(nidq_dur_time)
legend('expo','nidq')
saveas(gcf, [data_folder,'events_check',num2str(numel(expo_syncs))], 'png');
%%
fprintf('Assumed internal sampling rate expo: %i\n', sr_expo);
fprintf('Assumed sampling rate nidq: %i\n', sr_nidq);
% fprintf('Mean trial duration expo %.1f ms, min  %.1f ms, max %.1f ms\n', expo);
% fprintf('Mean trial duration NPX %.1f ms, min  %.1f ms, max %.1f ms\n', nidq);

% fprintf('Mean number of events %.1f per second \n', mean(sc(:))*1000/nidq(1));






end

