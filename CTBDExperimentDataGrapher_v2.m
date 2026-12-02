%% Recalculate interval values + plot flux/pressure + rejection + flow rate
% Start time is automatically chosen from pressure threshold.
% Rejection values above 99% are removed.
% Flux spikes more than 10 LMH above both neighboring points are removed.
% Equivalent flow-rate spikes are also removed.
% Neighboring valid points are connected across removed points.
% Date is extracted from filename.

clear;
clc;
close all;

%% Read CSV and treat #NV as missing

filename = "112026_Compaction_215psi.csv";
recovery = regexp(filename, '\d+%', 'match', 'once');

%% Get date from filename

dateCode = extractBefore(filename, "_");
dateObj = datetime(dateCode, ...
    'InputFormat', 'MMddyy');

dateText = string(dateObj, ...
    'MMMM d, yyyy');

opts = detectImportOptions(filename, ...
    'VariableNamingRule', 'preserve');

opts = setvaropts(opts, opts.VariableNames, ...
    'TreatAsMissing', '#NV');

data = readtable(filename, opts);

%% USER SETTINGS

pressureThreshold = 215;       % psi
dt_min = 7;                    % interval size in minutes
fluxSpikeThreshold = 10;       % LMH above both neighboring points

area_cm2 = 140;
area_m2 = area_cm2 / 10000;

% Flow-rate difference equivalent to the flux threshold
flowSpikeThreshold_LPM = ...
    fluxSpikeThreshold * area_m2 / 60;

%% Raw columns from CSV

time_min = data.("Time (min)");
mass = data.("Mass (g)");
temp = data.("Temperature (C)");
pressure = data.("Average Pressure (psi)");
feedCond = data.("Feed Conductivity (ms)");
permCond = data.("Permeate Conductivity (us)");

%% Force raw data to column vectors

time_min = time_min(:);
mass = mass(:);
temp = temp(:);
pressure = pressure(:);
feedCond = feedCond(:);
permCond = permCond(:);

%% Remove missing values

validIdx = ...
    ~isnan(time_min) & ...
    ~isnan(mass) & ...
    ~isnan(temp) & ...
    ~isnan(pressure) & ...
    ~isnan(feedCond) & ...
    ~isnan(permCond);

time_min = time_min(validIdx);
mass = mass(validIdx);
temp = temp(validIdx);
pressure = pressure(validIdx);
feedCond = feedCond(validIdx);
permCond = permCond(validIdx);

%% Sort data by time

[time_min, sortIdx] = sort(time_min);

mass = mass(sortIdx);
temp = temp(sortIdx);
pressure = pressure(sortIdx);
feedCond = feedCond(sortIdx);
permCond = permCond(sortIdx);

%% Find start time based on pressure threshold

startIdx = find(pressure > pressureThreshold, 1, 'first');

if isempty(startIdx)
    error('Pressure never goes above %.2f psi.', ...
        pressureThreshold);
end

startTime = time_min(startIdx);
startFeedCond = feedCond(startIdx);

fprintf('Start time = %.4f min\n', startTime);
fprintf('Pressure threshold = %.2f psi\n', ...
    pressureThreshold);
fprintf('Feed conductivity at start = %.4f mS\n', ...
    startFeedCond);

%% Shift time so pressure-threshold start is 0 min

shiftedRawTime = time_min - startTime;

keepIdx = shiftedRawTime >= 0;

time_min_afterStart = time_min(keepIdx);
shiftedTime_afterStart = shiftedRawTime(keepIdx);
mass_afterStart = mass(keepIdx);
temp_afterStart = temp(keepIdx);
pressure_afterStart = pressure(keepIdx);
feedCond_afterStart = feedCond(keepIdx);
permCond_afterStart = permCond(keepIdx);

%% Create shifted time points

maximumShiftedTime = max(shiftedTime_afterStart);

targetShiftedTimes = ...
    (0:dt_min:maximumShiftedTime)';

targetOriginalTimes = ...
    startTime + targetShiftedTimes;

numberOfIntervals = length(targetOriginalTimes);

idx = zeros(numberOfIntervals, 1);

for i = 1:numberOfIntervals

    [~, idx(i)] = min(abs( ...
        time_min_afterStart - targetOriginalTimes(i)));

end

%% Extract values at selected intervals

outTime_min = targetShiftedTimes;
outTime_s = outTime_min * 60;

outMass = mass_afterStart(idx);
outTemp = temp_afterStart(idx);
outPressure = pressure_afterStart(idx);
outFeedCond = feedCond_afterStart(idx);
outPermCond = permCond_afterStart(idx);

%% Force output variables to column vectors

outTime_min = outTime_min(:);
outTime_s = outTime_s(:);
outMass = outMass(:);
outTemp = outTemp(:);
outPressure = outPressure(:);
outFeedCond = outFeedCond(:);
outPermCond = outPermCond(:);

%% Calculate flux and flow rate

flux = NaN(numberOfIntervals, 1);
flowRate_LPM = NaN(numberOfIntervals, 1);

for i = 2:numberOfIntervals

    t1 = targetOriginalTimes(i - 1);
    t2 = targetOriginalTimes(i);

    intervalIdx = ...
        time_min_afterStart >= t1 & ...
        time_min_afterStart <= t2;

    massSegment = mass_afterStart(intervalIdx);
    timeSegment = time_min_afterStart(intervalIdx);

    if length(massSegment) < 2
        continue;
    end

    % Sum positive mass changes to handle a reset or tare
    massDifferences = diff(massSegment);
    positiveMassDifferences = max(massDifferences, 0);
    dMass_g = sum(positiveMassDifferences);

    % Assume water density: 1 g = 1 mL
    dVolume_L = dMass_g / 1000;

    % Use the actual available time span
    actualDt_min = ...
        timeSegment(end) - timeSegment(1);

    if actualDt_min <= 0
        continue;
    end

    actualDt_hr = actualDt_min / 60;

    % Flux in LMH
    flux(i) = ...
        dVolume_L / (area_m2 * actualDt_hr);

    % Flow rate in L/min
    flowRate_LPM(i) = ...
        dVolume_L / actualDt_min;

end

%% Calculate rejection rate

% Convert permeate conductivity from uS to mS
outPermCond_mS = outPermCond / 1000;

% Rejection = (feed - permeate) / feed
rejectionRate = ...
    (outFeedCond - outPermCond_mS) ./ outFeedCond;

rejectionPercent = rejectionRate * 100;

%% Remove invalid rejection values

rejectionPercent(rejectionPercent > 99) = NaN;
rejectionPercent(rejectionPercent < 0) = NaN;
rejectionPercent(~isfinite(rejectionPercent)) = NaN;

rejectionPercent = rejectionPercent(:);

%% Identify inaccurate flux and flow-rate spikes

badFluxPoint = false(numberOfIntervals, 1);
badFlowPoint = false(numberOfIntervals, 1);

for i = 2:numberOfIntervals - 1

    %% Flux spike test

    previousFlux = flux(i - 1);
    currentFlux = flux(i);
    nextFlux = flux(i + 1);

    if isfinite(previousFlux) && ...
       isfinite(currentFlux) && ...
       isfinite(nextFlux)

        badFluxPoint(i) = ...
            currentFlux > previousFlux + fluxSpikeThreshold && ...
            currentFlux > nextFlux + fluxSpikeThreshold;

    end

    %% Flow-rate spike test

    previousFlow = flowRate_LPM(i - 1);
    currentFlow = flowRate_LPM(i);
    nextFlow = flowRate_LPM(i + 1);

    if isfinite(previousFlow) && ...
       isfinite(currentFlow) && ...
       isfinite(nextFlow)

        badFlowPoint(i) = ...
            currentFlow > previousFlow + flowSpikeThreshold_LPM && ...
            currentFlow > nextFlow + flowSpikeThreshold_LPM;

    end

end

%% Valid plotting points

validFluxPlot = ...
    isfinite(flux) & ~badFluxPoint;

validFlowPlot = ...
    isfinite(flowRate_LPM) & ~badFlowPoint;

fprintf('Flux spike threshold = %.2f LMH\n', ...
    fluxSpikeThreshold);

fprintf('Equivalent flow spike threshold = %.6f L/min\n', ...
    flowSpikeThreshold_LPM);

fprintf('Removed %d flux spike(s) from Graph 1.\n', ...
    sum(badFluxPoint));

fprintf('Removed %d flow-rate spike(s) from Graph 3.\n', ...
    sum(badFlowPoint));

if any(badFluxPoint)

    fprintf('Flux spikes removed at shifted times:\n');
    disp(outTime_min(badFluxPoint));

end

if any(badFlowPoint)

    fprintf('Flow-rate spikes removed at shifted times:\n');
    disp(outTime_min(badFlowPoint));

end

%% Average time for 100 mL using filtered flow-rate values

filteredFlowRate = flowRate_LPM;
filteredFlowRate(badFlowPoint) = NaN;

positiveFlowIdx = ...
    isfinite(filteredFlowRate) & ...
    filteredFlowRate > 0;

avgFlow_LPM = mean( ...
    filteredFlowRate(positiveFlowIdx), ...
    'omitnan');

if isempty(avgFlow_LPM) || ...
   isnan(avgFlow_LPM) || ...
   avgFlow_LPM <= 0

    timeFor100mL_min = NaN;
    timeFor100mL_s = NaN;

else

    timeFor100mL_min = 0.100 / avgFlow_LPM;
    timeFor100mL_s = timeFor100mL_min * 60;

end

%% Create output table

result = table( ...
    outTime_min(:), ...
    outTime_s(:), ...
    outMass(:), ...
    flux(:), ...
    flowRate_LPM(:), ...
    outTemp(:), ...
    outPressure(:), ...
    outFeedCond(:), ...
    outPermCond(:), ...
    rejectionPercent(:), ...
    badFluxPoint(:), ...
    badFlowPoint(:), ...
    'VariableNames', { ...
    'ShiftedTime_min', ...
    'ShiftedTime_s', ...
    'Mass_g', ...
    'Flux_LMH', ...
    'FlowRate_LPM', ...
    'Temperature_C', ...
    'Pressure_psi', ...
    'FeedConductivity_mS', ...
    'PermeateConductivity_uS', ...
    'RejectionPercent', ...
    'FluxPointRemovedFromGraph1', ...
    'FlowPointRemovedFromGraph3'});

disp(result);

writetable( ...
    result, ...
    'calculated_interval_results_threshold_start.csv');

%% Graph 1: Flux and Pressure vs Shifted Time

figure;

yyaxis left

pFlux = plot( ...
    outTime_min(validFluxPlot), ...
    flux(validFluxPlot), ...
    '-o', ...
    'LineWidth', 2, ...
    'MarkerSize', 7, ...
    'MarkerFaceColor', [0 0.4470 0.7410], ...
    'MarkerEdgeColor', 'k', ...
    'Color', [0 0.4470 0.7410]);

ylabel( ...
    'Water Flux (J_w) [LMH]', ...
    'FontSize', 16);

ylim([40 85]);

yyaxis right

pPressure = plot( ...
    outTime_min, ...
    outPressure, ...
    '-d', ...
    'LineWidth', 2, ...
    'MarkerSize', 7, ...
    'MarkerFaceColor', [1 0 0], ...
    'MarkerEdgeColor', 'k', ...
    'Color', [1 0 0]);

ylabel( ...
    'Pressure [psi]', ...
    'FontSize', 16, ...
    'Rotation', 270);

ylim([160 240]);
xlabel( ...
    'Time Since Pressure Threshold [min]', ...
    'FontSize', 16);

title( ...
    ['Water Flux and Pressure Compared to Time ' ...
     'at 80% Recovery Compaction' recovery], ...
    'FontSize', 20);

subtitle( ...
    "Date: " + dateText, ...
    'FontSize', 14);

legend( ...
    [pPressure, pFlux], ...
    {'Pressure', 'Flux'}, ...
    'Location', 'northeast', ...
    'FontSize', 14);

grid off;
box on; %% hello
set(gca, 'FontSize', 14);
xlim([0 130]);

%% Graph 2: Rejection Rate vs Shifted Time

figure;

validRejectionPlot = isfinite(rejectionPercent);

plot( ...
    outTime_min(validRejectionPlot), ...
    rejectionPercent(validRejectionPlot), ...
    '-o', ...
    'LineWidth', 2, ...
    'MarkerSize', 7, ...
    'MarkerFaceColor', [0 0.4470 0.7410], ...
    'MarkerEdgeColor', 'k', ...
    'Color', [0 0.4470 0.7410]);

xlabel( ...
    'Time Since Pressure Threshold [min]', ...
    'FontSize', 16);

ylabel( ...
    'Rejection Rate [%]', ...
    'FontSize', 16);

title( ...
    ['Rejection Rate Compared to Time ' ...
     'at ' recovery ' Recovery of CTBD'], ...
    'FontSize', 20);

subtitle( ...
    "Date: " + dateText, ...
    'FontSize', 14);

box on;

set(gca, 'FontSize', 14);
xlim([0 140]);

%% Graph 3: Flow Rate vs Shifted Time

figure;

plot( ...
    outTime_min(validFlowPlot), ...
    flowRate_LPM(validFlowPlot), ...
    '-o', ...
    'LineWidth', 2, ...
    'MarkerSize', 7, ...
    'MarkerFaceColor', [0 0.4470 0.7410], ...
    'MarkerEdgeColor', 'k', ...
    'Color', [0 0.4470 0.7410]);

xlabel( ...
    'Time Since Pressure Threshold [min]', ...
    'FontSize', 16);

ylabel( ...
    'Flow Rate [L/min]', ...
    'FontSize', 16);

title( ...
    ['Flow Rate Compared to Time ' ...
     'at ' recovery ' Recovery of CTBD'], ...
    'FontSize', 20);

if isnan(timeFor100mL_min)

    subtitleText = ...
        "Date: " + dateText + ...
        " | Average time for 100 mL unavailable";

else

    subtitleText = sprintf( ...
        ['Date: %s | Average time for 100 mL = ' ...
         '%.2f min (%.1f s)'], ...
        dateText, ...
        timeFor100mL_min, ...
        timeFor100mL_s);

end

subtitle( ...
    subtitleText, ...
    'FontSize', 14);

box on;

set(gca, 'FontSize', 14);
xlim([0 140]);