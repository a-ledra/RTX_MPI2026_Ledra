function [codebooks, info] = pick_codebooks(snrEst, TfadeEst, TgapEst, nWanted, lutFile)
%PICK_CODEBOOKS Look up the best codebooks for the measured channel.
%   CODEBOOKS = PICK_CODEBOOKS(SNREST, TFADEEST, TGAPEST) returns the
%   codebooks that preprocess_codebooks.m found most accurate for the
%   tabulated condition closest to the estimated SNR (dB), fade length (s)
%   and time between fades (s).  One codebook per column, best first.
%
%   CODEBOOKS = PICK_CODEBOOKS(..., NWANTED) returns at most NWANTED of them.
%   CODEBOOKS = PICK_CODEBOOKS(..., NWANTED, LUTFILE) reads another table
%   (default 'preprocess_lookup.mat').
%
%   [CODEBOOKS, INFO] = ... also returns the matched table entry (SNR,
%   T_fade, T_gap, method and score of every codebook) and the best single
%   algorithm for that SNR range.
%
%   The closest SNR is taken on a dB scale (no noise counts as 40 dB);
%   the closest T_fade and T_gap
%   on a log scale, since the fading effects scale with orders of magnitude.
%
%   Example:
%       cb = pick_codebooks(2, 0.005, 0.05, 4);

    if nargin < 4 || isempty(nWanted), nWanted = Inf; end
    if nargin < 5 || isempty(lutFile), lutFile = 'preprocess_lookup.mat'; end
    S = load(lutFile, 'LUT', 'snrList', 'conds', 'rangeLo', 'rangeHi', 'rangeBest');

    % Closest tested SNR (dB).  No noise is treated as 40 dB, so very high
    % estimates map to the no-noise entry.
    cap = @(x) min(x, 40);
    [~, q] = min(abs(cap(S.snrList(:)) - cap(snrEst)));

    % Closest fading condition, on a log scale.
    dc = abs(log10(S.conds(:,1)) - log10(TfadeEst)) + ...
         abs(log10(S.conds(:,2)) - log10(TgapEst));
    [~, c] = min(dc);

    entry = S.LUT(q, c);
    K = min(nWanted, size(entry.codebooks, 2));
    codebooks = entry.codebooks(:, 1:K);

    info = entry;
    info.nReturned = K;
    r = find(snrEst >= S.rangeLo & snrEst <= S.rangeHi, 1, 'last');
    if isempty(r)
        info.rangeBestAlgorithm = "";
    else
        info.rangeBestAlgorithm = S.rangeBest(r, end);
    end
    if K == 0
        warning('pick_codebooks:none', ...
            'No codebook available at SNR %g dB (faithful set too small).', entry.snr);
    end
end
