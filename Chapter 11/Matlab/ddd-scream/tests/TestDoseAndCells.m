classdef TestDoseAndCells < matlab.unittest.TestCase
    %TESTDOSEANDCELLS NIEL tables, displacement damage dose and the degradation curves.

    methods (TestClassSetup)
        function addPackage(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(fileparts(mfilename('fullpath')))));
        end
    end

    methods (Test)
        function nielTablesMatchPublishedValues(tc)
            % Summers et al. (1993), Appendix: GaAs 1 MeV protons 5.402e-2, electrons 2.656e-5
            tc.verifyEqual(ddd_niel(1, 'proton', 'GaAs_Summers1993'), 5.402e-2, 'RelTol', 1e-6);
            tc.verifyEqual(ddd_niel(1, 'electron', 'GaAs_Summers1993'), 2.656e-5, 'RelTol', 1e-6);
            % Messenger et al. (2010) quote NRL's GaAs values at 1 MeV: protons 5.33e-2, electrons 2.66e-5
            tc.verifyEqual(ddd_niel(1, 'proton', 'GaAs'), 5.33e-2, 'RelTol', 0.03);
            tc.verifyEqual(ddd_niel(1, 'electron', 'GaAs_Summers1993'), 2.66e-5, 'RelTol', 0.002);
            % SR-NIEL (threshold 10 eV) and NRL 1993 differ by about 10 % for electrons
            E = [0.5 1 2 3 5 10];
            r = ddd_niel(E, 'electron', 'GaAs') ./ ddd_niel(E, 'electron', 'GaAs_Summers1993');
            tc.verifyGreaterThan(r, 0.85); tc.verifyLessThan(r, 0.95);
        end

        function nielInterpolationAndLimits(tc)
            T = ddd_niel([], 'proton', 'GaAs');
            k = T.N > 0;
            tc.verifyEqual(ddd_niel(T.E(k), 'proton'), T.N(k), 'RelTol', 1e-12);
            tc.verifyEqual(ddd_niel(1e-6, 'proton'), 0);                          % below threshold
            tc.verifyEqual(ddd_niel(1e5, 'proton'), T.N(end), 'RelTol', 1e-12);   % constant above
            tc.verifyEqual(ddd_niel(0.1, 'electron'), 0);
            tc.verifyError(@() ddd_niel(1, 'proton', 'Unobtainium'), 'ddd:niel');
        end

        function doseOfANarrowSpectrumIsFluenceTimesNiel(tc)
            E = linspace(0.99, 1.01, 401)'; f = ones(size(E)) / 0.02 * 1e10;    % 1e10 cm^-2 at ~1 MeV
            tc.verifyEqual(ddd_dose(E, f, 'proton'), 1e10*ddd_niel(1, 'proton'), 'RelTol', 1e-3);
            % electrons at 1 MeV: the same for any n (normalization at 1 MeV)
            for n = [0.67 1 1.7 2]
                tc.verifyEqual(ddd_dose(E, f, 'electron', n), 1e10*ddd_niel(1, 'electron'), 'RelTol', 2e-3);
            end
            % at 3 MeV the dose scales with (NIEL(3)/NIEL(1))^(n-1)
            E3 = 3*E; f3 = f/3;
            D1 = ddd_dose(E3, f3, 'electron', 1); D2 = ddd_dose(E3, f3, 'electron', 2);
            tc.verifyEqual(D2/D1, ddd_niel(3, 'electron')/ddd_niel(1, 'electron'), 'RelTol', 2e-3);
        end

        function doseIsLinearAndColumnwise(tc)
            E = logspace(-3, 2, 300)'; f = 1e9*E.^-1.5;
            D = ddd_dose(E, [f 3*f], 'proton');
            tc.verifyEqual(D(2), 3*D(1), 'RelTol', 1e-12);
            tc.verifyError(@() ddd_dose(E(1:end-1), f, 'proton'), 'ddd:dose');
        end

        function degradationFormula(tc)
            c = ddd_cell('Emcore ATJ');
            tc.verifyEqual(ddd_degradation(0, 0, 'Emcore ATJ'), 1);
            tc.verifyEqual(ddd_degradation(1e10, 0, 'Emcore ATJ'), 1 - 0.199*log10(1 + 1e10/1.2e9), 'RelTol', 1e-12);
            % common C: Eq. 7 reduces to Dd = Dp + Rep*De
            [~, Dd] = ddd_degradation(2e9, 5e9, 'Emcore ATJ');
            tc.verifyEqual(Dd, 2e9 + 0.17*5e9, 'RelTol', 1e-12);
            tc.verifyEqual(c.Dxe, 1.2e9/0.17, 'RelTol', 1e-12);
            % separate C: electrons alone follow the electron curve
            c = ddd_cell('Spectrolab 3J EOL');
            De = logspace(8, 12, 9);
            tc.verifyEqual(ddd_degradation(0*De, De, 'Spectrolab 3J EOL'), 1 - c.Ce*log10(1 + De/c.Dxe), 'RelTol', 1e-12);
            % monotonic in both doses
            r = ddd_degradation(logspace(7, 12, 50), 1e9*ones(1, 50), 'GaAs/Ge SJ (MPTB)', 'Voc');
            tc.verifyTrue(all(diff(r) < 0));
        end

        function cellTableIsConsistent(tc)
            T = ddd_cell();
            for i = 1:height(T)
                c = ddd_cell(T.cell(i), T.parameter(i));
                id = sprintf('%s %s', c.cell, c.parameter);
                tc.verifyTrue(c.Cp > 0 && c.Cp < 1 && c.Ce > 0 && c.Ce < 1, id);
                tc.verifyTrue(c.Dxp > 1e7 && c.Dxp < 1e12 && c.Dxe > 1e7 && c.Dxe < 1e14, id);
                tc.verifyTrue(c.n >= 0.5 && c.n <= 3, id);
                for nl = split(c.niel, '|')'
                    tc.verifyNotEmpty(ddd_niel([], 'proton', nl), id);
                    tc.verifyNotEmpty(ddd_niel([], 'electron', nl), id);
                end
                tc.verifyNotEmpty(c.source, id);
            end
        end

        function cellLookupErrors(tc)
            tc.verifyError(@() ddd_cell('No such cell'), 'ddd:cell');
            tc.verifyError(@() ddd_cell('GaAs/Ge SJ'), 'ddd:cell');                % ambiguous
            tc.verifyError(@() ddd_cell('Emcore ATJ', 'Voc'), 'ddd:cell');         % no such curve
            tc.verifyError(@() ddd_degradation(-1, 0, 'Emcore ATJ'), 'ddd:dose');
        end
    end
end
