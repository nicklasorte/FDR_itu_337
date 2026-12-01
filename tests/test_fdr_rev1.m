classdef test_fdr_rev1 < fdr_test_base
    methods (Test)
        function matchedRectangular(testCase)
            % Rectangular 10 MHz transmitter into an ideal 10 MHz receiver: FDR = OTR = 0 dB.
            o = fdr_rev1([], tx_spectrum_rev1([], 'rect', 10), rx_selectivity_rev1([], 'ideal', 10), 0);
            testCase.verifyEqual([o.fdr_db o.otr_db o.ofr_db], [0 0 0], 'AbsTol', 1e-6);
        end
        function narrowReceiverOtr(testCase)
            % 10 MHz into an ideal 1 MHz receiver: OTR = 10log10(10/1) = 10 dB; tuned 4.5 MHz
            % off center the receiver still sits inside the carrier: FDR = 10 dB, OFR = 0.
            o = fdr_rev1([], tx_spectrum_rev1([], 'rect', 10), rx_selectivity_rev1([], 'ideal', 1), [0 4.5]);
            testCase.verifyEqual(o.fdr_db, [10 10], 'AbsTol', 1e-6);
            testCase.verifyEqual(o.otr_db, 10, 'AbsTol', 1e-6);
        end
        function noOverlapIsInfinite(testCase)
            o = fdr_rev1([], tx_spectrum_rev1([], 'rect', 10), rx_selectivity_rev1([], 'ideal', 1), 6);
            testCase.verifyTrue(isinf(o.fdr_db));
        end
        function butterworthAdjacent(testCase)
            % Receiver 0.5 MHz below a 10 MHz carrier's lower edge (df = 5.5 MHz), 1 MHz
            % Butterworth: scipy quadrature of (1/10)*int 1/(1+((f+5.5)/0.5)^(2n)) over
            % [-5, 5] gives -22.945/-24.945/-26.311 dB admitted, so FDR = 22.945/24.945/26.311.
            n = [4 6 8]; want = [22.945 24.945 26.311];
            for k = 1:3
                o = fdr_rev1([], tx_spectrum_rev1([], 'rect', 10), ...
                    rx_selectivity_rev1([], 'butterworth', 1, 'order', n(k)), 5.5);
                testCase.verifyEqual(o.fdr_db, want(k), 'AbsTol', 0.005);
            end
        end
        function butterworthWideChannel(testCase)
            % 17 MHz Butterworth tuned 14.5 MHz below the carrier center: FDR 13.288/16.930/20.044 dB.
            n = [4 6 8]; want = [13.288 16.930 20.044];
            for k = 1:3
                o = fdr_rev1([], tx_spectrum_rev1([], 'rect', 10), ...
                    rx_selectivity_rev1([], 'butterworth', 17, 'order', n(k)), 14.5);
                testCase.verifyEqual(o.fdr_db, want(k), 'AbsTol', 0.005);
            end
        end
        function sm1541MaskIntoAdjacentChannel(testCase)
            % SM.1541 space mask, 10 MHz, extent 250%: total power
            % 10 + 2*(5/3)*(2^-3 - 6^-3) = 10.40123; power in [-6, -5] MHz
            % (5/3)*(2^-3 - 2.2^-3) = 0.051810; FDR = 10log10(10.40123/0.051810) = 23.027 dB.
            o = fdr_rev1([], tx_spectrum_rev1([], 'sm1541_space', 10), rx_selectivity_rev1([], 'ideal', 1), 5.5);
            testCase.verifyEqual(o.fdr_db, 23.027, 'AbsTol', 0.002);
            testCase.verifyEqual(o.tx_power, 10.40123, 'AbsTol', 1e-4);
        end
        function fccLimitIntoAdjacentChannel(testCase)
            % 25.202(f) at 36 dBW: in-band-to-4 kHz ratio 2500; 25 dB -> 7.906 per MHz
            % (5-10 MHz offset), 35 dB -> 0.7906 (10-25 MHz). Total 10 + 2(5*7.906 + 15*0.7906)
            % = 112.774; in [-6, -5] MHz: 7.906; FDR = 11.543 dB (the limit allows more
            % out-of-band power than the carrier itself).
            o = fdr_rev1([], tx_spectrum_rev1([], 'fcc25202f', 10, 'p_tx_dbw', 36), ...
                rx_selectivity_rev1([], 'ideal', 1), 5.5);
            testCase.verifyEqual(o.fdr_db, 11.543, 'AbsTol', 0.002);
        end
        function fdrNonDecreasingWithOffset(testCase)
            o = fdr_rev1([], tx_spectrum_rev1([], 'sm1541_space', 10), ...
                rx_selectivity_rev1([], 'butterworth', 1, 'order', 4), 5:0.5:20);
            testCase.verifyGreaterThanOrEqual(diff(o.fdr_db), -1e-6);
            testCase.verifySize(o.fdr_db, [1 31]);
        end
    end
end
