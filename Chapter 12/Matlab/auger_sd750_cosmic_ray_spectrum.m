% ==========================================
% Differential Flux – Auger SD750
% ==========================================
% Data: Pierre Auger Observatory Open Data, SD750 event summary
% (dataSummarySD750.csv; Pierre Auger Collaboration, Zenodo record 6867688),
% licensed CC BY-SA 4.0.
% Energies in eV; flux from the total exposure; events above the 1e17 eV
% full-efficiency threshold; spectral-index fit on bins with >= 50 events; bins with
% >= 10 events plotted with Poisson error bars. Revised October 2026.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 12.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019a or later, no toolboxes. Tested with R2026b.
% Inputs: dataSummarySD750.csv (Pierre Auger Open Data, in ../Data/PierreAuger).
% Outputs: 2 figures and a console summary.

clear; clc; close all;

%% 1. Load event file
dataDir = fullfile(fileparts(mfilename('fullpath')), '..', 'Data', 'PierreAuger');
events = readtable(fullfile(dataDir, 'dataSummarySD750.csv'));

%% 2. Extract energy and exposure

% Energy in the file is in EeV (1 EeV = 1e18 eV)
E = events.sd_energy * 1e18;   % eV

% Exposure is the cumulative exposure at event time; the total exposure of
% the data set is its final (largest) value
expo = events.sd_exposure;     % km^2 sr yr

% Remove invalid entries
valid = E > 0 & expo > 0 & ~isnan(E) & ~isnan(expo);
E = E(valid);
expo = expo(valid);
expoTot = max(expo);           % total exposure [km^2 sr yr]

% Full-efficiency threshold of the SD750 array (zenith <= 40 deg is already
% applied in the data release)
E_min = 1e17;                  % eV
E = E(E >= E_min);

%% 3. Define logarithmic bins
nbins = 25;

edges = logspace(log10(E_min), log10(max(E)), nbins+1);
centers = sqrt(edges(1:end-1).*edges(2:end));
dE = diff(edges);

%% 4. Bin counts

counts = histcounts(E, edges);

%% 5. Compute differential flux (with Poisson uncertainty)

flux = counts ./ (expoTot .* dE);
flux_err = sqrt(counts) ./ (expoTot .* dE);   % 1-sigma Poisson uncertainty (sqrt(N))

% Convert units:
% km^2 → m^2  (×1e6)
% yr → s      (×31557600)

flux = flux ./ (1e6 * 31557600);
flux_err = flux_err ./ (1e6 * 31557600);

% Plot only well-populated bins. The highest-energy bins hold a handful of
% events each, and showers at these energies are poorly contained by the
% small SD750 array, so they say little about the spectrum; empty bins
% have no flux.
N_plot = 10;
show = counts >= N_plot;
fprintf('Bins plotted: %d of %d (>= %d events). Sparse bins not plotted:\n', nnz(show), nbins, N_plot);
for k = find(counts > 0 & ~show)
    fprintf('  %.2g eV: %d event(s)\n', centers(k), counts(k));
end

%% 6. Plot Physical Flux

figure;
errorbar(centers(show), flux(show), flux_err(show), 'bo', 'LineWidth', 1.2, 'MarkerSize', 6)
set(gca, 'XScale', 'log', 'YScale', 'log')
xlim([min(centers(show))/1.25, max(centers(show))*1.25])
ylim([min(flux(show)-flux_err(show))/1.25, max(flux(show)+flux_err(show))*1.25])
grid on
xlabel('Energy (eV)')
ylabel('Flux (m^{-2} s^{-1} sr^{-1} eV^{-1})')
title(sprintf('Pierre Auger SD750 Cosmic Ray Spectrum (bins with \\geq %d events)', N_plot))
set(gca,'FontSize',12)

%% 7. E^3 scaled version

figure;
errorbar(centers(show), centers(show).^3 .* flux(show), centers(show).^3 .* flux_err(show), ...
    'ro', 'LineWidth', 1.2, 'MarkerSize', 6)
set(gca, 'XScale', 'log', 'YScale', 'log')
xlim([min(centers(show))/1.25, max(centers(show))*1.25])
ylim([min(centers(show).^3 .* (flux(show)-flux_err(show)))/1.1, max(centers(show).^3 .* (flux(show)+flux_err(show)))*1.1])
grid on
xlabel('Energy (eV)')
ylabel('E^3 \times Flux (eV^2 m^{-2} s^{-1} sr^{-1})')
title('Auger SD750 Spectrum (E^3 scaled)')
set(gca,'FontSize',12)

%% 8. Estimate spectral index (well-populated bins only)

fitBins = counts >= 50;   % sparse high-energy bins (few events) would bias an unweighted fit
p = polyfit(log10(centers(fitBins)), log10(flux(fitBins)), 1);
gamma = -p(1);

fprintf('\nEstimated spectral index gamma ~ %.2f (bins with >= 50 events, %.2g-%.2g eV)\n', ...
    gamma, min(centers(fitBins)), max(centers(fitBins)));
