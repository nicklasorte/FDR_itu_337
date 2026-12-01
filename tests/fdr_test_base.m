classdef fdr_test_base < matlab.unittest.TestCase
    %FDR_TEST_BASE Puts src/ on the path for every test class.
    methods (TestClassSetup)
        function addPaths(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'src')));
        end
    end
end
