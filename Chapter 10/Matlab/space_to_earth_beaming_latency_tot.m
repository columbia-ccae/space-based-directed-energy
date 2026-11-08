% space_to_earth_beaming_latency_tot.m
% Extension of space_to_earth_beaming_simplified.m (same two satellites, 2,000 and
% 10,000 km altitude, 55 deg, and the same site, Columbia University): time on top
% (ToT) for the elevation masks of the book's "LOS cones" (0, 10, 30 deg), and for each
% pass above 30 deg its duration, the share spent in eclipse, the signal latency
% (one-way light time) and the Doppler shift of the beam, over one day.
% ToT is the overhead time in line of sight above the minimum elevation (book,
% Chapter 10). The satellites' 45 deg half-angle antennas cover the whole 30 deg
% elevation cone at both altitudes, so steering them adds no ToT here. Atmospheric
% drag is negligible at these altitudes and is not modelled.
% From the authors' Word document "Space to Earth Power Beaming Use-Case with Latency and Refined ToT.docx".
% Revised October 2026: rebuilt from an unfinished draft.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2023b or later (eclipse analysis) with the Satellite Communications
%   Toolbox and Aerospace Toolbox. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 2 figures and a console summary; 3-D viewer in a desktop session.

startTime = datetime(2024,12,12,0,0,0);
stopTime = startTime + days(1);
sampleTime = 10;              % s (fine enough for pass durations and Doppler)
masks = [0 10 30];            % minimum elevation angles of the LOS cones [deg]
passMask = 30;                % elevation mask for the per-pass table [deg]
f_beam = 10e9;                % power beaming frequency for the Doppler shift [Hz]
c = 299792458;                % speed of light [m/s]

sc = satelliteScenario(startTime, stopTime, sampleTime);
sats = [satellite(sc, 8378e3, 0.005, 55, 90, 0, 0, Name="SBS Sat 1 (2,000 km)"), ...
        satellite(sc, 16378e3, 0.005, 55, 90, 0, 0, Name="SBS Sat 2 (10,000 km)")];
gs = groundStation(sc, 40.8075, -73.9626, Name="Columbia University", MinElevationAngle=passMask);
if usejava('desktop')   % 3-D viewer: needs a desktop MATLAB session
    satelliteScenarioViewer(sc);
    for k = 1:numel(sats), access(sats(k), gs); end   % draws the access lines
end

nSat = numel(sats);
fig1 = figure('Name','Elevation and eclipses','Position',[100 100 900 600]);
fig2 = figure('Name','Latency and Doppler','Position',[150 150 900 600]);
dayLength = seconds(stopTime - startTime);
anyView = false;
for k = 1:nSat
    sat = sats(k);
    [~, el, r] = aer(gs, sat);                 % elevation [deg] and range [m] over time
    [~, ~, t] = states(sat);
    t = t(:); el = el(:); r = r(:);
    rdot = gradient(r, sampleTime);            % range rate [m/s]
    latency_ms = r/c*1e3;                      % one-way light time [ms]
    doppler_kHz = -f_beam*rdot/c/1e3;          % Doppler shift of the beam [kHz]

    % eclipse status from the eclipse intervals (umbra and penumbra)
    e = eclipseIntervals(eclipse(sat, IncludeLunarEclipse=true));
    inEcl = false(size(t));
    for j = 1:height(e)
        inEcl = inEcl | (t >= e.StartTime(j) & t <= e.EndTime(j));
    end

    % time on top for each LOS cone (samples x sampleTime, as in the simplified script)
    fprintf('\n%s\n  ToT over one day:', sat.Name);
    for m = masks
        tot = nnz(el >= m)*sampleTime;
        fprintf('  %2d deg mask %5.0f min (%4.1f %%);', m, tot/60, 100*tot/dayLength);
    end
    fprintf('\n  sunlit %.1f %% of the day\n', 100*(1 - mean(inEcl)));

    % passes above passMask
    inView = el >= passMask;
    d = diff([false; inView; false]);
    iStart = find(d == 1); iEnd = find(d == -1) - 1;
    fprintf('  Passes above %d deg:\n  %-4s %-20s %9s %10s %16s %14s\n', passMask, '#', 'start (UTC)', 'ToT [min]', 'eclipse', 'latency [ms]', 'Doppler [kHz]');
    for j = 1:numel(iStart)
        idx = iStart(j):iEnd(j);
        fprintf('  %-4d %-20s %9.1f %9.0f%% %7.1f - %5.1f %14.0f\n', j, string(t(iStart(j)), 'dd-MMM HH:mm:ss'), ...
            numel(idx)*sampleTime/60, 100*mean(inEcl(idx)), min(latency_ms(idx)), max(latency_ms(idx)), max(abs(doppler_kHz(idx))));
    end
    anyView = anyView | inView;

    % plots: elevation with eclipses, and latency / Doppler during passes
    figure(fig1);
    subplot(nSat, 1, k);
    elPlot = el; elPlot(el < 0) = NaN;
    area(t, 90*inEcl, 'FaceColor', [0.85 0.85 0.85], 'EdgeColor', 'none'); hold on;
    plot(t, elPlot, 'b', 'LineWidth', 1.2);
    yline(passMask, 'r:', sprintf('%d deg mask', passMask));
    ylim([0 90]); ylabel('Elevation [deg]'); grid on;
    title(sprintf('%s over %s (grey: eclipse)', sat.Name, gs.Name));
    figure(fig2);
    lat = latency_ms; lat(~inView) = NaN;
    dop = doppler_kHz; dop(~inView) = NaN;
    subplot(2, 1, 1); plot(t, lat, 'LineWidth', 1.5); hold on;
    subplot(2, 1, 2); plot(t, dop, 'LineWidth', 1.5); hold on;
end
fprintf('\nEither satellite above %d deg: %.0f min (%.1f %% of the day)\n', passMask, ...
    nnz(anyView)*sampleTime/60, 100*nnz(anyView)*sampleTime/dayLength);

figure(fig2);
subplot(2, 1, 1); ylabel('One-way latency [ms]'); grid on;
title(sprintf('Signal latency and Doppler shift during the passes above %d deg', passMask));
legend([sats.Name], 'Location', 'best');
subplot(2, 1, 2); ylabel(sprintf('Doppler at %.0f GHz [kHz]', f_beam/1e9)); xlabel('Time'); grid on;
figure(fig1); xlabel('Time');

if usejava('desktop')
    play(sc);
end
