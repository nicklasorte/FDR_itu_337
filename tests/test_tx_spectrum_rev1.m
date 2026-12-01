classdef test_tx_spectrum_rev1 < fdr_test_base
    methods (Test)
        function rectangular(testCase)
            tx = tx_spectrum_rev1([], 'rect', 10);
            testCase.verifyEqual(tx.psd([-5 0 5 5.01]), [1 1 1 0]);
            testCase.verifyEqual(tx.support_mhz, [-5 5]);
        end
        function sm1541Values(testCase)
            % F = 100*|f|/10: at |f| = 5.0001 (F ~ 50%) attenuation 40log10(2) = 12.041 dB;
            % at 10 MHz (100%) 40log10(3) = 19.085 dB; at 20 MHz (200%) 40log10(5) = 27.959 dB.
            tx = tx_spectrum_rev1([], 'sm1541_space', 10);
            testCase.verifyEqual(-10*log10(tx.psd([5.0001 10 20])), [12.041 19.085 27.959], 'AbsTol', 0.001);
        end
        function fccValues(testCase)
            % 25 dB re total power in 4 kHz -> PSD re in-band = 10^-2.5 * 2500 = +8.979 dB at
            % 50-100%; 35 dB -> -1.021 dB at 100-250%; 43 + 36 = 79 dB -> -45.021 dB beyond.
            tx = tx_spectrum_rev1([], 'fcc25202f', 10, 'p_tx_dbw', 36, 'extent_pct', 400);
            testCase.verifyEqual(10*log10(tx.psd([7 15 30])), [8.979 -1.021 -45.021], 'AbsTol', 0.001);
        end
        function fccNeedsPower(testCase)
            testCase.verifyError(@() tx_spectrum_rev1([], 'fcc25202f', 10), 'tx_spectrum_rev1:power');
        end
        function floorApplies(testCase)
            tx = tx_spectrum_rev1([], 'sm1541_space', 10, 'floor_db', -20);
            testCase.verifyEqual(10*log10(tx.psd(24)), -20, 'AbsTol', 1e-9);
        end
        function badKind(testCase)
            testCase.verifyError(@() tx_spectrum_rev1([], 'nope', 10), 'tx_spectrum_rev1:kind');
        end
    end
end
