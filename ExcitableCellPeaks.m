% -------------------------------------------------------------------------
% PARAMETERS
% -------------------------------------------------------------------------
% frame_tolerance = 3 frames
% deriv_min_height = 0.006
% deriv_prominence = 0.005
% deriv_min_width = 2.1 frames
% dt = 0.2 s per frame (5 fps)
%
%% 1. Load data
% Use variables already in the workspace if they exist.
% Otherwise, try to load TraceExport.mat.
requiredPresent = exist('MagTraces1','var') && exist('ShamTraces1','var') && ...
exist('data','var') && isstruct(data) && isfield(data,'MagOn');
if ~requiredPresent
if isfile('NewExport.mat')
load('NewExport.mat');
else
error(['MagTraces1, ShamTraces1, and data.MagOn must be in the ' ...
'workspace, or NewExport.mat must be in the current folder.']);
end
end
% Basic input checks.
if ~isnumeric(MagTraces1) || ~isnumeric(ShamTraces1) || ...
ndims(MagTraces1) ~= 2 || ndims(ShamTraces1) ~= 2
error('MagTraces1 and ShamTraces1 must be numeric 2-D matrices.');
end
if size(MagTraces1,2) ~= size(ShamTraces1,2)
error('MagTraces1 and ShamTraces1 must have the same number of frames.');
end
if size(data.MagOn,1) < 2 || size(data.MagOn,2) < 2
error('data.MagOn must contain stimulus frames in data.MagOn(2,1:2).');
end
%% 2. Analysis settings
% These are the same values used in the original analysis script.
frame_tolerance = 3;
deriv_min_height = 0.006;
deriv_prominence = 0.005;
deriv_min_width = 2.1;
20
dt = 0.2; % 5 frames/s
% Kept for documentation only. Not used by the detector.
baseline_ceiling = 0.1; %#ok<NASGU>
% Read stimulus frames from the workspace.
stim1_frame = round(data.MagOn(2,1));
stim2_frame = round(data.MagOn(2,2));
stim_frames = [stim1_frame, stim2_frame];
num_frames = size(MagTraces1,2);
if any(~isfinite(stim_frames)) || any(stim_frames < 1) || ...
any(stim_frames > num_frames)
error('Stimulus frames from data.MagOn are outside the trace bounds.');
end
%% 3. Run classification on magnetic and sham traces
% The same detector is applied to both datasets.
MagDetection = classifyTracesExact(MagTraces1,stim_frames,frame_tolerance, ...
deriv_prominence,deriv_min_height,deriv_min_width,dt);
ShamDetection = classifyTracesExact(ShamTraces1,stim_frames,frame_tolerance, ...
deriv_prominence,deriv_min_height,deriv_min_width,dt);
%% 4. Build summary table
% Count silent, active, and responding traces for each condition.
ClassificationSummary = [ ...
summarizeCondition("Magnetic",MagDetection.Class); ...
summarizeCondition("Sham",ShamDetection.Class)];
% Show the summary in the MATLAB command window.
fprintf('\n==============================================================\n');
fprintf('TRACE CLASSIFICATION SUMMARY\n');
fprintf('Detector: prominence %.3f, height %.3f, width %.1f\n', ...
deriv_prominence,deriv_min_height,deriv_min_width);
fprintf('Stimulus frames: %d and %d\n', stim1_frame,stim2_frame);
fprintf('Response window: +/- %d frames\n', frame_tolerance);
fprintf('==============================================================\n');
disp(ClassificationSummary);
%% 5. Save outputs
% Save one summary file, two trace-level files, and one MATLAB results file.
writetable(ClassificationSummary,'NewExport_classification_summary.csv');
writetable(MagDetection(:,1:7),'NewExport_MagTraces1_classification.csv');
writetable(ShamDetection(:,1:7),'NewExport_ShamTraces1_classification.csv');
save('NewExport_classification_results.mat', ...
'ClassificationSummary','MagDetection','ShamDetection', ...
'frame_tolerance','deriv_min_height','deriv_prominence', ...
'deriv_min_width','dt','stim_frames');
fprintf('Saved:\n');
fprintf(' NewExport_classification_summary.csv\n');
fprintf(' NewExport_MagTraces1_classification.csv\n');
fprintf(' NewExport_ShamTraces1_classification.csv\n');
fprintf(' NewExport_classification_results.mat\n');
%% Local function: classify traces
function Results = classifyTracesExact(traces,stimFrames,frameTolerance, ...
21
derivProminence,derivMinHeight,derivMinWidth,dt)
% Prepare output arrays.
numTraces = size(traces,1);
Class = strings(numTraces,1);
NumEvents = zeros(numTraces,1);
NumWindowEvents = zeros(numTraces,1);
NumOutsideEvents = zeros(numTraces,1);
RespondsToStim1 = false(numTraces,1);
RespondsToStim2 = false(numTraces,1);
EventOnsetFrames = cell(numTraces,1);
EventOnsetTimes_s = cell(numTraces,1);
DerivativePeakFrames = cell(numTraces,1);
% Process each trace separately.
for r = 1:numTraces
% Original fluorescence trace.
orig_trace = traces(r,:);
% Time derivative of the trace.
dtrace = gradient(orig_trace);
% Detect positive derivative peaks.
[~,d_locs] = findpeaks(dtrace, ...
'MinPeakProminence',derivProminence, ...
'MinPeakHeight',derivMinHeight, ...
'MinPeakWidth',derivMinWidth);
% These arrays hold derivative peaks and event onsets.
trace_deriv_peaks = [];
trace_onsets = [];
% Find local minima in the original trace.
min_indices = find(islocalmin(orig_trace));
% Assign one onset to each derivative peak.
for p = 1:length(d_locs)
current_d_peak = d_locs(p);
% Use the last local minimum before the derivative peak.
preceding_mins = min_indices(min_indices < current_d_peak);
if ~isempty(preceding_mins)
calculated_onset = preceding_mins(end);
else
calculated_onset = 1;
end
% If there is no minimum between this peak and the previous one,
% keep the same onset for both peaks.
if ~isempty(trace_onsets)
last_onset = trace_onsets(end);
last_d_peak = trace_deriv_peaks(end);
mins_between = min_indices( ...
min_indices > last_d_peak & ...
min_indices < current_d_peak);
if isempty(mins_between)
calculated_onset = last_onset;
22
end
end
trace_deriv_peaks(end+1) = current_d_peak; %#ok<AGROW>
trace_onsets(end+1) = calculated_onset; %#ok<AGROW>
end
% Remove duplicate onsets.
unique_onsets = unique(trace_onsets);
% Check whether any onset is close to either stimulus.
nearStim1 = abs(unique_onsets - stimFrames(1)) <= frameTolerance;
nearStim2 = abs(unique_onsets - stimFrames(2)) <= frameTolerance;
inWindow = nearStim1 | nearStim2;
% Store counts and flags.
NumEvents(r) = numel(unique_onsets);
NumWindowEvents(r) = sum(inWindow);
NumOutsideEvents(r) = sum(~inWindow);
RespondsToStim1(r) = any(nearStim1);
RespondsToStim2(r) = any(nearStim2);
EventOnsetFrames{r} = unique_onsets;
EventOnsetTimes_s{r} = (unique_onsets - 1) * dt;
DerivativePeakFrames{r} = trace_deriv_peaks;
% Assign one final class per trace.
% Responding takes priority over active.
if any(inWindow)
Class(r) = "responding";
elseif ~isempty(unique_onsets)
Class(r) = "active";
else
Class(r) = "silent";
end
end
% Build the output table.
TraceID = (1:numTraces)';
Class = categorical(Class,["silent","active","responding"]);
Results = table(TraceID,Class,NumEvents,NumWindowEvents, ...
NumOutsideEvents,RespondsToStim1,RespondsToStim2, ...
EventOnsetFrames,EventOnsetTimes_s,DerivativePeakFrames);
end
%% Local function: summarize one condition
function Summary = summarizeCondition(conditionName,classes)
% Count traces in each class.
total = numel(classes);
nSilent = sum(classes == 'silent');
nActive = sum(classes == 'active');
nResponding = sum(classes == 'responding');
% Convert counts to percentages.
Condition = string(conditionName);
Total = total;
Silent = nSilent;
23
Active = nActive;
Responding = nResponding;
Silent_pct = 100 * nSilent / total;
Active_pct = 100 * nActive / total;
Responding_pct = 100 * nResponding / total;
% Build one-row summary table.
Summary = table(Condition,Total,Silent,Active,Responding, ...
Silent_pct,Active_pct,Responding_pct);
end