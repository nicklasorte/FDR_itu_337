classdef test_rx_selectivity_rev1 < fdr_test_base
    methods (Test)
        function idealPassband(testCase)
            rx = rx_selectivity_rev1([], 'ideal', 2);
            testCase.verifyEqual(rx.h2([-1 0 1 1.01]), [1 1 1 0]);
        end
        function butterworthHalfPowerAndSkirt(testCase)
            % |H|^2 = 1/(1 + (2f/B)^(2n)): at f = B/2 -> 0.5 (-3.0103 dB); order 4, B = 1,
            % f = 1 MHz -> 1/(1 + 2^8) = 1/257 -> -24.099 dB.
            rx = rx_selectivity_rev1([], 'butterworth', 1, 'order', 4);
            testCase.verifyEqual(10*log10(rx.h2([0.5 1])), [-3.0103 -24.099], 'AbsTol', 1e-3);
            testCase.verifyEqual(rx.h2(0), 1, 'AbsTol', 1e-12);
        end
        function tableInterpolatesInDb(testCase)
            % Points (0, 0 dB), (1, -20 dB): at 0.5 MHz -> -10 dB; beyond the table held at -20 dB.
            rx = rx_selectivity_rev1([], 'table', 1, 'f_mhz', [0; 1], 'h_db', [0; -20]);
            testCase.verifyEqual(10*log10(rx.h2([0.5 3])), [-10 -20], 'AbsTol', 1e-9);
        end
        function tableNeedsPoints(testCase)
            testCase.verifyError(@() rx_selectivity_rev1([], 'table', 1, 'f_mhz', 0, 'h_db', 0), 'rx_selectivity_rev1:table');
        end
        function badKind(testCase)
            testCase.verifyError(@() rx_selectivity_rev1([], 'nope', 1), 'rx_selectivity_rev1:kind');
        end
    end
end
