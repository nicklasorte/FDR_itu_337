function out = fdr_rev1(app, tx, rx, df_mhz)
%FDR_REV1 Frequency-dependent rejection, ITU-R SM.337 Annex 1:
%   FDR(df) = 10*log10( int P(f) df / int P(f) |H(f + df)|^2 df )
%           = OTR + OFR(df),
%   where P is the transmitter PSD (tx_spectrum_rev1), H the receiver
%   selectivity (rx_selectivity_rev1), and df_mhz = transmitter center minus
%   receiver tuned frequency (MHz; vector allowed). OTR is FDR at df = 0.
%   Returns out.fdr_db, out.otr_db, out.ofr_db (same size as df_mhz) and
%   out.admitted (linear fraction of transmitter power the receiver passes,
%   10^(-FDR/10)), and out.tx_power (integral of the PSD; the in-band part
%   equals the bandwidth in MHz, since the PSD is relative to in-band).
%   Built-ins: integral (adaptive quadrature) with waypoints at every
%   spectrum and selectivity breakpoint.
arguments
    app %#ok<INUSA>
    tx (1,1) struct
    rx (1,1) struct
    df_mhz double
end
lo = tx.support_mhz(1); hi = tx.support_mhz(2);
den = integral(tx.psd, lo, hi, 'Waypoints', inner(tx.breaks_mhz, lo, hi), 'RelTol', 1e-10, 'AbsTol', 0);
num0 = coupled(tx, rx, 0, lo, hi);
otr = 10*log10(den/num0);
fdr = zeros(size(df_mhz));
for k = 1:numel(df_mhz)
    fdr(k) = 10*log10(den/coupled(tx, rx, df_mhz(k), lo, hi));
end
out = struct('fdr_db', fdr, 'otr_db', otr, 'ofr_db', fdr - otr, 'admitted', 10.^(-fdr/10), 'tx_power', den);
end

function v = coupled(tx, rx, df, lo, hi)
wp = inner([tx.breaks_mhz, rx.breaks_mhz - df], lo, hi);
v = integral(@(f) tx.psd(f).*rx.h2(f + df), lo, hi, 'Waypoints', wp, 'RelTol', 1e-10, 'AbsTol', 0);
end

function w = inner(w, lo, hi)
w = unique(w(w > lo & w < hi));
end
