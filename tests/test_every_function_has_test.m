classdef test_every_function_has_test < fdr_test_base
    methods (Test)
        function oneTestFilePerFunction(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            files = dir(fullfile(root, 'src', '*.m'));
            for k = 1:numel(files)
                name = files(k).name(1:end-2);
                testCase.verifyTrue(isfile(fullfile(root, 'tests', ['test_' name '.m'])), name);
            end
        end
    end
end
