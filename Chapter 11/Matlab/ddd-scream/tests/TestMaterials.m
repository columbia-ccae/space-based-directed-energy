classdef TestMaterials < matlab.unittest.TestCase
    %TESTMATERIALS Shield-material tables: integrity, and accuracy of the methods used for materials NIST lacks.

    properties
        here
    end

    methods (TestClassSetup)
        function addPackage(tc)
            tc.here = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(tc.here));
        end
    end

    methods (Test)
        function everyMaterialLoads(tc)
            T = ddd_material();
            tc.verifyGreaterThanOrEqual(height(T), 30);
            for i = 1:height(T)
                for p = ["proton" "electron"]
                    m = ddd_material(T.material(i), p);
                    id = sprintf('%s, %s', T.material(i), p);
                    tc.verifyGreaterThan(m.density, 0, id);
                    tc.verifyTrue(all(m.S > 0) && all(isfinite(m.S)), id);
                    tc.verifyTrue(all(diff(m.R) > 0), [id ': range must increase']);
                    tc.verifyTrue(all(diff(m.Rp) > 0), [id ': projected range must increase']);
                    tc.verifyLessThanOrEqual(m.Rp ./ m.R, 1 + 1e-3, id);
                end
            end
        end

        function rangeIsIntegralOfInverseStoppingPower(tc)
            % data integrity: R(E) - R(E1) = integral dE/S for all tables (NIST tables to ~2 %)
            T = ddd_material();
            for i = 1:height(T)
                for p = ["proton" "electron"]
                    m = ddd_material(T.material(i), p);
                    I = m.R(1) + cumtrapz(log(m.E), m.E ./ m.S);
                    k = m.E >= 0.05;
                    tc.verifyEqual(I(k), m.R(k), 'RelTol', 0.02, sprintf('%s, %s', T.material(i), p));
                end
            end
        end

        function betheScalingAccuracyOnNistPairs(tc)
            % predict NIST PSTAR materials from a similar PSTAR material, as done for GaAs, MgF2,
            % Ta, ITO, InP, ZnO and the alloys; errors stated in the README
            pairs = {'kapton', 'mylar'; 'mylar', 'kapton'; 'gold', 'platinum'; 'platinum', 'gold';
                'tungsten', 'gold'; 'pyrex', 'silicon_dioxide'; 'silicon', 'aluminum'; 'aluminum', 'silicon';
                'germanium', 'copper'; 'calcium_fluoride', 'lithium_fluoride'; 'silver', 'tin'; 'iron', 'titanium'};
            idx = readtable(fullfile(tc.here, 'data', 'nist', 'index.csv'), 'CommentStyle', '#', 'TextType', 'string');
            for k = 1:size(pairs, 1)
                t = pstar(tc.here, pairs{k, 1}); r = pstar(tc.here, pairs{k, 2});
                it = idx(idx.key == pairs{k, 1}, :); ir = idx(idx.key == pairs{k, 2}, :);
                S = r.S .* ddd_bethe_ratio(r.E, it.ZA, it.I_eV, ir.ZA, ir.I_eV);
                e = abs(S ./ t.S - 1);
                id = sprintf('%s from %s', pairs{k, 1}, pairs{k, 2});
                tc.verifyLessThan(max(e(t.E >= 5 & t.E <= 1000)), 0.03, [id ', 5-1000 MeV']);
                tc.verifyLessThan(max(e(t.E >= 0.5 & t.E < 5)), 0.08, [id ', 0.5-5 MeV']);
                tc.verifyLessThan(max(e(t.E >= 0.01 & t.E < 0.5)), 0.5, [id ', 0.01-0.5 MeV']);
            end
        end

        function braggAdditivityReproducesNistCompounds(tc)
            % NIST builds most compounds from the elements at low energy: element Bragg additivity
            % reproduces PSTAR Kapton, Mylar, PMMA and nylon below 0.1 MeV
            AW = struct('H', 1.008, 'C', 12.011, 'N', 14.007, 'O', 15.999);
            el = struct('H', 'hydrogen', 'C', 'amorphous_carbon', 'N', 'nitrogen', 'O', 'oxygen');
            cases = {'kapton', {'C', 22; 'H', 10; 'N', 2; 'O', 5}; 'mylar', {'C', 10; 'H', 8; 'O', 4};
                'pmma', {'C', 5; 'H', 8; 'O', 2}; 'nylon', {'C', 6; 'H', 11; 'N', 1; 'O', 1}};
            for k = 1:size(cases, 1)
                t = pstar(tc.here, cases{k, 1}); c = cases{k, 2};
                M = sum(cellfun(@(s, n) AW.(s)*n, c(:, 1), c(:, 2)));
                S = 0;
                for i = 1:size(c, 1)
                    S = S + AW.(c{i, 1})*c{i, 2}/M * pstar(tc.here, el.(c{i, 1})).S;
                end
                e = abs(S ./ t.S - 1);
                tc.verifyLessThan(max(e(t.E < 0.1)), 0.005, cases{k, 1});
                tc.verifyLessThan(max(e), 0.04, cases{k, 1});
            end
        end

        function adhesiveRecipesAgree(tc)
            % DC 93-500 (PDMS) from condensed compounds (used) vs from the elements: the spread is
            % the uncertainty of the adhesive's proton stopping power
            m = ddd_material('DC 93-500', 'proton');
            w = [0.32395 0.08156 0.21575 0.37874];
            S2 = w(1)*pstar(tc.here, 'amorphous_carbon').S + w(2)*pstar(tc.here, 'hydrogen').S + ...
                w(3)*pstar(tc.here, 'oxygen').S + w(4)*pstar(tc.here, 'silicon').S;
            e = abs(S2 ./ m.S - 1);
            tc.verifyLessThan(max(e(m.E >= 0.3)), 0.03);
            tc.verifyLessThan(max(e), 0.15);
        end

        function nistTablesMatchReferenceValues(tc)
            % well-known NIST reference values for liquid water at 1 MeV: proton total stopping
            % power 260.8 MeV cm^2/g (PSTAR), electron CSDA range 0.4367 g/cm^2 (ESTAR)
            w = pstar(tc.here, 'water');
            tc.verifyEqual(interp1(w.E, w.S, 1), 260.8, 'RelTol', 1e-3);
            M = readmatrix(fullfile(tc.here, 'data', 'nist', 'estar_water.csv'), 'NumHeaderLines', 3);
            tc.verifyEqual(interp1(M(:, 1), M(:, 5), 1), 0.4367, 'RelTol', 1e-3);
        end

        function unknownMaterialIsAnError(tc)
            tc.verifyError(@() ddd_material('unobtainium', 'proton'), 'ddd:material');
            tc.verifyError(@() ddd_material('CMG', 'neutron'), 'ddd:particle');
        end
    end
end

function t = pstar(here, key)
M = readmatrix(fullfile(here, 'data', 'nist', ['pstar_' key '.csv']), 'NumHeaderLines', 3);
t = struct('E', M(:, 1), 'S', M(:, 4), 'R', M(:, 5));
end
