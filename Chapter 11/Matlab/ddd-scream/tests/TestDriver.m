classdef TestDriver < matlab.unittest.TestCase
    %TESTDRIVER ddd_scream: inputs, shields, combination of particles and sides, regression values.

    properties
        P   % proton spectrum [E Phi], AP-like
        El  % electron spectrum [E Phi], AE-like
    end

    methods (TestClassSetup)
        function setup(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(fileparts(mfilename('fullpath')))));
            Ep = logspace(-1, log10(400), 25)';
            tc.P = [Ep 1e14*Ep.^-1.5.*exp(-Ep/30)];
            Ee = logspace(log10(0.04), log10(7), 20)';
            tc.El = [Ee 5e14*exp(-Ee/0.6)];
        end
    end

    methods (Test)
        function regressionValues(tc)
            % guards against unintended changes; update only after a deliberate change
            R = ddd_scream(tc.P, tc.El);
            tc.verifyEqual([R.Dp R.De R.r], [2.7201e+11 2.8711e+09 0.53074], 'RelTol', 1e-3);
            R = ddd_scream(tc.P, tc.El, 'Front', {'MgF2', 0.1; 'CMG', 152.4; 'DC 93-500', 50.8}, ...
                'Back', {'Ge', 140; 'Kapton', 50; 'Al', 1000}, 'Cell', 'Spectrolab 3J EOL');
            tc.verifyEqual([R.DpFront R.DpBack R.De R.r], [4.1478e+10 2.2254e+09 2.8192e+09 0.64626], 'RelTol', 1e-3);
        end

        function fileAndMatrixInputsAgree(tc)
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            fx = fullfile(d.Folder, 'p.xlsx'); ft = fullfile(d.Folder, 'p.txt');
            writecell({'comment'; ''; ''; ''}, fx, 'Range', 'A1');
            writematrix(tc.P, fx, 'Range', 'A5');
            fid = fopen(ft, 'w'); fprintf(fid, 'c\nc\nc\nc\n'); fprintf(fid, '%.10e\t%.10e\n', tc.P'); fclose(fid);
            R0 = ddd_scream(tc.P, []);
            tc.verifyEqual(ddd_scream(fx, []).Dp, R0.Dp, 'RelTol', 1e-9);
            tc.verifyEqual(ddd_scream(ft, []).Dp, R0.Dp, 'RelTol', 1e-9);
        end

        function timeSeriesEqualsSeparateRuns(tc)
            R = ddd_scream([tc.P tc.P(:, 2)*3], [tc.El tc.El(:, 2)*3]);
            R1 = ddd_scream(tc.P, tc.El);
            tc.verifyEqual(R.Dp, [1 3]*R1.Dp, 'RelTol', 1e-12);
            tc.verifyEqual(R.De, [1 3]*R1.De, 'RelTol', 1e-12);
            tc.verifyEqual(R.r(1), R1.r, 'RelTol', 1e-12);
            tc.verifyLessThan(R.r(2), R.r(1));
            tc.verifyEqual(size(R.fp), [200 2]);
        end

        function sourcesAddUp(tc)
            R = ddd_scream({tc.P, [tc.P(:, 1) 0.2*tc.P(:, 2)]}, []);
            tc.verifyEqual(R.Dp, 1.2*ddd_scream(tc.P, []).Dp, 'RelTol', 1e-9);
        end

        function backSideAddsTheOtherHemisphere(tc)
            L = {'CMG', 50.8};
            R = ddd_scream(tc.P, tc.El, 'Front', L, 'Back', L);
            tc.verifyEqual(R.DpBack, R.DpFront, 'RelTol', 1e-12);
            tc.verifyEqual(R.Dp, 2*R.DpFront, 'RelTol', 1e-12);
            R = ddd_scream(tc.P, tc.El, 'Front', L);
            tc.verifyEqual([R.DpBack R.DeBack], [0 0]);
        end

        function particlesCombineAsInMessenger2010(tc)
            R = ddd_scream(tc.P, tc.El, 'Cell', 'Spectrolab 3J EOL');
            c = R.coefficients;
            tc.verifyEqual(R.Dpe, c.Dxp*((1 + R.De/c.Dxe)^(c.Ce/c.Cp) - 1), 'RelTol', 1e-12);
            tc.verifyEqual(R.r, 1 - c.Cp*log10(1 + (R.Dp + R.Dpe)/c.Dxp), 'RelTol', 1e-12);
            tc.verifyEqual(R.re, 1 - c.Ce*log10(1 + R.De/c.Dxe), 'RelTol', 1e-12);
            tc.verifyLessThan(R.r, min(R.rp, R.re));
        end

        function cellSetsNielAndExponent(tc)
            R = ddd_scream([], tc.El, 'Cell', 'Emcore ATJ');
            tc.verifyEqual(R.n, 1.8);
            tc.verifyEqual(R.niel, "GaAs|GaAs_Summers1993");
            Ro = ddd_scream([], tc.El, 'Cell', 'Emcore ATJ', 'NIEL', 'GaAs');
            tc.verifyLessThan(Ro.De, R.De);              % SR-NIEL is below NRL's 1993 electron NIEL
        end

        function doseOnly(tc)
            R = ddd_scream(tc.P, tc.El, 'Cell', '');
            tc.verifyTrue(isnan(R.r) && R.Dp > 0 && R.De > 0 && R.n == 1);
            R2 = ddd_scream(tc.P, tc.El, 'Cell', '', 'ElectronN', 1.8);
            tc.verifyNotEqual(R2.De, R.De);
        end

        function tailIsReported(tc)
            R = ddd_scream(tc.P, tc.El);
            tc.verifyEqual(R.tailp, tc.P(end, 2), 'RelTol', 1e-12);
            tc.verifyEqual(R.taile, tc.El(end, 2), 'RelTol', 1e-12);
        end

        function mismatchedInputsAreRejected(tc)
            tc.verifyError(@() ddd_scream([tc.P tc.P(:, 2)], tc.El), 'ddd:spectra');
            tc.verifyError(@() ddd_scream({tc.P, [tc.P tc.P(:, 2)]}, []), 'ddd:spectra');
            tc.verifyError(@() ddd_scream(tc.P(:, 1), []), 'ddd:spectra');
            tc.verifyError(@() ddd_scream('no such file.xlsx', []), 'ddd:file');
        end
    end
end
