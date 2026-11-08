classdef TestCodeQuality < matlab.unittest.TestCase
    %TESTCODEQUALITY The Code Analyzer reports nothing for the package, its tests and validation scripts.

    methods (Test)
        function codeAnalyzerIsClean(tc)
            here = fileparts(fileparts(mfilename('fullpath')));
            files = [dir(fullfile(here, '*.m')); dir(fullfile(here, 'tests', '*.m')); ...
                dir(fullfile(here, 'validation', '*.m'))];
            tc.assertNotEmpty(files);
            for k = 1:numel(files)
                f = fullfile(files(k).folder, files(k).name);
                msg = checkcode(f);
                tc.verifyEmpty(msg, sprintf('%s: %s', files(k).name, strjoin(string({msg.message}), '; ')));
            end
        end
    end
end
