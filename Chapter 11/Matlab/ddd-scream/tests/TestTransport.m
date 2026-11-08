classdef TestTransport < matlab.unittest.TestCase
    %TESTTRANSPORT Slowed-down spectra: analytic limits, conservation and an independent forward calculation.

    properties
        Eg    % energies of a test spectrum [MeV]
        Phig  % integral fluence above Eg [cm^-2], exact power law between the points
    end

    methods (TestClassSetup)
        function addPackage(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(fileparts(mfilename('fullpath')))));
            tc.Eg = logspace(-1, log10(400), 30)';
            tc.Phig = 1e12 * tc.Eg.^-2.5;
        end
    end

    methods (Test)
        function noShieldIsHalfTheIncidentSpectrum(tc)
            for p = ["proton" "electron"]
                [Eo, f] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {}, char(p), 'Emin', 0.1);
                g = 2.5e12 * Eo.^-3.5;                         % -dPhi/dE of the power law
                k = Eo < 0.999*tc.Eg(end);
                tc.verifyEqual(f(k), 0.5*g(k), 'RelTol', 1e-9);
            end
        end

        function hemisphereIsALinearFactor(tc)
            [~, f1] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'CMG', 50}, 'proton');
            [~, f2] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'CMG', 50}, 'proton', 'Hemisphere', 1);
            tc.verifyEqual(f2, 2*f1, 'RelTol', 1e-12);
        end

        function zeroThicknessLayerChangesNothing(tc)
            [~, f1] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'CMG', 50}, 'proton');
            [~, f2] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'Ge', 0; 'CMG', 50; 'DC 93-500', 0}, 'proton');
            tc.verifyEqual(f2, f1, 'RelTol', 1e-10);
        end

        function splitLayerEqualsOneLayer(tc)
            % in the continuous slowing-down approximation a slab can be cut anywhere
            for p = ["proton" "electron"]
                [E1, f1] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'SiO2', 75}, char(p));
                [~, f2] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'SiO2', 20; 'SiO2', 55}, char(p));
                D1 = ddd_dose(E1, f1, char(p)); D2 = ddd_dose(E1, f2, char(p));
                tc.verifyEqual(D2, D1, 'RelTol', 2e-3, sprintf('%s: dose of split layer', p));
                k = f1 > 1e-3*max(f1);
                tc.verifyEqual(f2(k), f1(k), 'RelTol', 1e-2, sprintf('%s: spectrum of split layer', p));
            end
        end

        function transmittedParticlesMatchIncidentAboveCutoff(tc)
            % particles leaving with energy above E' = particles entering above E0(E', mu):
            %   integral_E'^Eend f dE = h * integral_0^1 Phi(>E0(E', mu)) dmu
            stacks = {{'CMG', 76.2}, {'MgF2', 10; 'CMG', 50.8; 'DC 93-500', 25.4}, {'Ge', 300}, {'Al', 1000}};
            for p = ["proton" "electron"]
                for s = 1:numel(stacks)
                    L = stacks{s};
                    [Eo, f] = ddd_slowed_spectrum(tc.Eg, tc.Phig, L, char(p), 'Npoints', 400);
                    above = flipud(cumtrapz(flipud(log(Eo)), flipud(-f.*Eo)));
                    [mu, w] = gaussLegendre01(400);
                    for Ep = [0.05 0.3 1 3 10]
                        if Ep < Eo(1) || Ep > 50, continue, end
                        E0 = entryEnergy(Ep, mu, L, char(p));
                        PhiE0 = exp(interp1(log(tc.Eg), log(tc.Phig), log(E0), 'linear', NaN));
                        PhiE0(~isfinite(PhiE0) & E0 >= tc.Eg(end)) = 0;
                        expect = 0.5 * sum(w .* PhiE0);
                        got = interp1(Eo, above, Ep);
                        tc.verifyEqual(got, expect, 'RelTol', 0.01, ...
                            sprintf('%s, stack %d, E'' = %g MeV', p, s, Ep));
                    end
                end
            end
        end

        function doseMatchesIndependentForwardCalculation(tc)
            % forward: follow (E0, mu) through the stack and add up g(E0)*NIEL(E'(E0, mu))
            stacks = {{'CMG', 50.8}, {'CMG', 152.4; 'DC 93-500', 50.8}, {'Ge', 300}};
            for p = ["proton" "electron"]
                for s = 1:numel(stacks)
                    L = stacks{s};
                    [Eo, f] = ddd_slowed_spectrum(tc.Eg, tc.Phig, L, char(p));
                    D = ddd_dose(Eo, f, char(p));
                    Dfwd = forwardDose(tc.Eg, L, char(p));
                    tc.verifyEqual(D, Dfwd, 'RelTol', 0.01, sprintf('%s, stack %d', p, s));
                end
            end
        end

        function emergingFluenceNeverExceedsIncident(tc)
            % slowing down only lowers energies: emerging fluence above E' <= h * Phi(>E')
            [Eo, f] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'CMG', 50.8; 'DC 93-500', 25.4}, 'proton', 'Npoints', 400);
            above = flipud(cumtrapz(flipud(log(Eo)), flipud(-f.*Eo)));
            inc = 0.5 * exp(interp1(log(tc.Eg), log(tc.Phig), log(Eo), 'linear', 'extrap'));
            inc = inc - 0.5*tc.Phig(end);                      % nothing above the last energy
            k = Eo > tc.Eg(1) & Eo < 0.9*tc.Eg(end);
            tc.verifyLessThanOrEqual(above(k) ./ inc(k), 1 + 2e-3);
        end

        function integralAndDifferentialInputsAgree(tc)
            g = 2.5e12 * tc.Eg.^-3.5;
            [E1, f1] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'CMG', 50.8}, 'proton');
            [~, f2] = ddd_slowed_spectrum(tc.Eg, g, {'CMG', 50.8}, 'proton', 'SpectrumType', 'differential');
            tc.verifyEqual(ddd_dose(E1, f2, 'proton'), ddd_dose(E1, f1, 'proton'), 'RelTol', 1e-6);
        end

        function conversionConservesFluence(tc)
            % integral -> differential: the differential spectrum integrates back to Phi(E1) - Phi(Eend),
            % also for coarse, non-power-law spectra and a spectrum that ends with zero
            E = [0.1 0.2 0.5 1 2 5 10 30 100]';
            Phi = [5e11 3e11 9e10 2e10 3e9 2e8 1e7 3e5 0]';
            [Eo, f] = ddd_slowed_spectrum(E, Phi, {}, 'proton', 'Emin', 0.1, 'Npoints', 4000);
            tc.verifyEqual(2*trapz(Eo, f), Phi(1), 'RelTol', 2e-3);
        end

        function powerLawTailAddsTheMissingSpectrum(tc)
            % a power-law spectrum cut at 100 MeV with a power-law tail = the spectrum up to 10 GeV
            k = tc.Eg <= 100.1;
            Ef = [tc.Eg; logspace(log10(500), 4, 8)'];
            [Eo1, f1] = ddd_slowed_spectrum(tc.Eg(k), tc.Phig(k), {'CMG', 50.8}, 'proton', 'Tail', 'powerlaw');
            [Eo2, f2] = ddd_slowed_spectrum(Ef, 1e12*Ef.^-2.5, {'CMG', 50.8}, 'proton');
            tc.verifyEqual(ddd_dose(Eo1, f1, 'proton'), ddd_dose(Eo2, f2, 'proton'), 'RelTol', 5e-3);
            [~, ~, info] = ddd_slowed_spectrum(tc.Eg(k), tc.Phig(k), {'CMG', 50.8}, 'proton');
            tc.verifyEqual(info.tail, tc.Phig(find(k, 1, 'last')), 'RelTol', 1e-12);
        end

        function resultsConvergeWithResolution(tc)
            L = {'CMG', 50.8; 'DC 93-500', 25.4};
            for p = ["proton" "electron"]
                [E1, f1] = ddd_slowed_spectrum(tc.Eg, tc.Phig, L, char(p));
                [E2, f2] = ddd_slowed_spectrum(tc.Eg, tc.Phig, L, char(p), 'Npoints', 800, 'Nmu', 1600);
                tc.verifyEqual(ddd_dose(E1, f1, char(p)), ddd_dose(E2, f2, char(p)), 'RelTol', 3e-3, char(p));
            end
        end

        function projectedRangesStopMoreProtons(tc)
            [E1, f1] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'CMG', 50.8}, 'proton');
            [~, f2] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'CMG', 50.8}, 'proton', 'Range', 'projected');
            tc.verifyLessThan(ddd_dose(E1, f2, 'proton'), ddd_dose(E1, f1, 'proton'));
            [~, f3] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {}, 'proton', 'Range', 'projected');
            [~, f4] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {}, 'proton');
            tc.verifyEqual(f3, f4, 'RelTol', 1e-12);
            [~, f5] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'CMG', 50.8}, 'electron', 'Range', 'projected');
            [~, f6] = ddd_slowed_spectrum(tc.Eg, tc.Phig, {'CMG', 50.8}, 'electron');
            tc.verifyEqual(f5, f6, 'RelTol', 1e-12);       % electrons always use the CSDA range
        end

        function badInputsAreRejected(tc)
            tc.verifyError(@() ddd_slowed_spectrum([1; 0.5], [2; 1], {}, 'proton'), 'ddd:spectrum');
            tc.verifyError(@() ddd_slowed_spectrum(tc.Eg, tc.Phig, {'CMG', -1}, 'proton'), 'ddd:layers');
            tc.verifyError(@() ddd_slowed_spectrum(tc.Eg, tc.Phig, {'unobtainium', 1}, 'proton'), 'ddd:material');
            tc.verifyError(@() ddd_slowed_spectrum(tc.Eg, 0*tc.Phig, {}, 'proton'), 'ddd:spectrum');
            tc.verifyError(@() ddd_slowed_spectrum(tc.Eg, tc.Phig, {}, 'neutron'), ?MException);
            tc.verifyError(@() ddd_slowed_spectrum(tc.Eg, NaN*tc.Phig, {}, 'proton'), ?MException);
        end
    end
end

function E0 = entryEnergy(Ep, mu, L, particle)
% energy at entry of the stack of a particle leaving with Ep at direction mu (independent of the code)
E0 = Ep * ones(size(mu));
for k = size(L, 1):-1:1
    m = ddd_material(L{k, 1}, particle);
    t = L{k, 2}*1e-4*m.density;
    R = exp(interp1(log(m.E), log(m.R), log(E0), 'linear', 'extrap')) + t./mu;
    E0 = exp(interp1(log(m.R), log(m.E), log(R), 'linear', Inf));
end
end

function D = forwardDose(E, L, particle)
% h * integral dmu integral g(E0) NIEL(E'(E0, mu)) dE0 for g = 2.5e12 E^-3.5 on [E(1), E(end)]
[mu, w] = gaussLegendre01(400);
E0 = logspace(log10(E(1)), log10(E(end)), 6000)';
g = 2.5e12 * E0.^-3.5;
Ex = repmat(E0, 1, numel(mu));
for k = 1:size(L, 1)                                   % outermost first
    m = ddd_material(L{k, 1}, particle);
    t = L{k, 2}*1e-4*m.density;
    R = exp(interp1(log(m.E), log(m.R), log(Ex), 'linear', 'extrap')) - t./mu;
    Ex(R <= 0) = 0;
    pos = R > 0;
    Ex(pos) = exp(interp1(log(m.R), log(m.E), log(R(pos)), 'linear', 'extrap'));
end
lo = 1e-3; if strcmp(particle, 'electron'), lo = 1e-2; end
N = ddd_niel(Ex, particle) .* (Ex >= lo);              % the code's spectra start at lo
D = 0.5 * trapz(log(E0), (g .* E0) .* (N * w(:)));
end

function [x, w] = gaussLegendre01(n)
b = (1:n-1) ./ sqrt(4*(1:n-1).^2 - 1);
[V, D] = eig(diag(b, 1) + diag(b, -1));
[x, o] = sort((diag(D)' + 1)/2);
w = V(1, o).^2;
end
