function rx = rx_selectivity_rev1(app, kind, bw_mhz, opts)
%RX_SELECTIVITY_REV1 Receiver selectivity |H(f)|^2 for ITU-R SM.337 FDR, as a
%   struct: rx.h2 (handle, linear power response of frequency offset from
%   the receiver's tuned frequency in MHz, 1 in the passband),
%   rx.breaks_mhz, rx.label.
%   kind:
%     'ideal'        1 over +-bw/2 (the 3 dB bandwidth), 0 outside
%     'butterworth'  analog Butterworth of order opts.order, 3 dB width bw
%     'table'        measured or specified response: opts.f_mhz (offsets),
%                    opts.h_db (dB re passband), linear interpolation in dB,
%                    held at the end values outside the table
%   Built-ins: butter ('s'), freqs, interp1.
arguments
    app %#ok<INUSA>
    kind (1,:) char
    bw_mhz (1,1) double {mustBePositive}
    opts.order (1,1) double {mustBeInteger, mustBePositive} = 4
    opts.f_mhz (:,1) double = []
    opts.h_db (:,1) double = []
end
half = bw_mhz/2;
switch kind
    case 'ideal'
        h2 = @(f) double(abs(f) <= half);
        breaks = [-half half];
        label = 'ideal';
    case 'butterworth'
        [bz, az] = butter(opts.order, 2*pi*half*1e6, 's');
        h2 = @(f) abs(freqs(bz, az, 2*pi*f*1e6)).^2;
        breaks = [-half half];
        label = sprintf('butterworth%d', opts.order);
    case 'table'
        if numel(opts.f_mhz) < 2 || numel(opts.f_mhz) ~= numel(opts.h_db)
            error('rx_selectivity_rev1:table', 'table needs matching opts.f_mhz and opts.h_db (>= 2 points).');
        end
        fmin = min(opts.f_mhz); fmax = max(opts.f_mhz);
        hlo = opts.h_db(opts.f_mhz == fmin); hhi = opts.h_db(opts.f_mhz == fmax);
        h2 = @(f) (f < fmin).*10.^(hlo(1)/10) + (f > fmax).*10.^(hhi(1)/10) + ...
            (f >= fmin & f <= fmax).*10.^(interp1(opts.f_mhz, opts.h_db, min(max(f, fmin), fmax), 'linear')/10);
        breaks = opts.f_mhz.';
        label = 'table';
    otherwise
        error('rx_selectivity_rev1:kind', 'Unknown kind "%s".', kind);
end
rx = struct('h2', h2, 'breaks_mhz', breaks, 'bw_mhz', bw_mhz, 'label', label);
end
