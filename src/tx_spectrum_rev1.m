function tx = tx_spectrum_rev1(app, kind, bw_mhz, opts)
%TX_SPECTRUM_REV1 Transmitter power spectral density for ITU-R SM.337 FDR,
%   as a struct: tx.psd (handle, linear PSD relative to the in-band PSD, of
%   frequency offset from the carrier center in MHz), tx.support_mhz (where
%   the PSD can be nonzero), tx.breaks_mhz (discontinuities), tx.label.
%   kind:
%     'rect'          flat over +-bw/2, zero outside
%     'sm1541_space'  flat in band; out of band 40*log10(F/50 + 1) dBsd
%                     (ITU-R SM.1541 space services), F = offset from the
%                     center in percent of the necessary bandwidth
%     'fcc25202f'     flat in band; out of band the 47 CFR 25.202(f)
%                     attenuation re total mean power in any 4 kHz: 25 dB
%                     for F in [50, 100]%, 35 dB to 250%, 43 + 10log10(P)
%                     beyond (opts.p_tx_dbw)
%   opts.extent_pct: out-of-band extent from the center, percent of bw
%     (default 250, the SM.1541 OOB domain boundary for most services).
%   opts.floor_db: PSD floor re in-band (default -Inf).
arguments
    app %#ok<INUSA>
    kind (1,:) char
    bw_mhz (1,1) double {mustBePositive}
    opts.extent_pct (1,1) double {mustBeGreaterThanOrEqual(opts.extent_pct, 50)} = 250
    opts.floor_db (1,1) double = -Inf
    opts.p_tx_dbw (1,1) double = NaN
end
half = bw_mhz/2;
ext = bw_mhz*opts.extent_pct/100;
fl = 10^(opts.floor_db/10);
pct = @(f) 100*abs(f)/bw_mhz;
switch kind
    case 'rect'
        psd = @(f) double(abs(f) <= half);
        support = [-half half];
        breaks = [-half half];
    case 'sm1541_space'
        psd = @(f) (abs(f) <= half) + (abs(f) > half).*max(10.^(-4*log10(pct(f)/50 + 1)), fl);
        support = [-ext ext];
        breaks = [-half half];
    case 'fcc25202f'
        if isnan(opts.p_tx_dbw)
            error('tx_spectrum_rev1:power', 'fcc25202f needs opts.p_tx_dbw for the 43 + 10log10(P) limit.');
        end
        rel = bw_mhz*1e6/4e3;                                   % in-band PSD to total power per 4 kHz
        att = @(F) 25*(F <= 100) + 35*(F > 100 & F <= 250) + (43 + opts.p_tx_dbw)*(F > 250);
        psd = @(f) (abs(f) <= half) + (abs(f) > half).*max(rel*10.^(-att(pct(f))/10), fl);
        support = [-ext ext];
        breaks = bw_mhz*[-2.5 -1 -0.5 0.5 1 2.5];
    otherwise
        error('tx_spectrum_rev1:kind', 'Unknown kind "%s".', kind);
end
breaks = breaks(breaks >= support(1) & breaks <= support(2));
tx = struct('psd', psd, 'support_mhz', support, 'breaks_mhz', breaks, 'bw_mhz', bw_mhz, 'label', kind);
end
