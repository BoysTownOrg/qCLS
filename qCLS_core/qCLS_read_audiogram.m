function [thr, units, src] = qCLS_read_audiogram(subjectID, datadir)
%QCLS_READ_AUDIOGRAM  Audiometric thresholds for a subject, if any are on file.
%
%   [thr, units, src] = qCLS_read_audiogram(subjectID)
%   [thr, units, src] = qCLS_read_audiogram(subjectID, datadir)
%
% Looks for datadir/<subjectID>_audiogram.txt, default datadir 'data'.
%
% thr    1x10 thresholds at 250 500 750 1000 1500 2000 3000 4000 6000 8000 Hz,
%        NaN where not measured, or [] when no file exists
% units  'hl' or 'spl' as declared in the file, or '' when there is no file
% src    the path read, or '' when there is none
%
% File format. Blank lines and lines beginning # are ignored except for the
% units declaration. One line must read
%
%     # units: HL
%
% or SPL. The thresholds are ten whitespace-separated numbers, on one line or
% several, in the frequency order above. Use NaN or a bare dash for a
% frequency that was not tested. For example:
%
%     # units: HL
%     # 250 500 750 1k 1.5k 2k 3k 4k 6k 8k
%     10 15 15 20 25 35 45 50 55 60
%
% Returning [] rather than erroring when the file is absent is deliberate:
% a missing audiogram is the normal case and must leave the procedure exactly
% as it was, so that adding this changes nothing until a file is put there.
%
% The units declaration is required because qCLS_audiogram_prior is fitted
% against dB SPL, and a dB HL value passed as SPL shifts the prior by the
% RETSPL, 30 dB at 250 Hz. That is larger than the scatter the prior is built
% on, so it would bias the low frequencies quietly rather than fail.

    if (nargin < 2 || isempty(datadir)), datadir = 'data'; end
    thr = []; units = ''; src = '';

    if (isempty(subjectID)), return; end
    if (isstring(subjectID)), subjectID = char(subjectID); end
    f = fullfile(datadir, [subjectID '_audiogram.txt']);
    if (~isfile(f)), return; end
    src = f;

    txt = fileread(f);
    lines = regexp(txt, '\r\n|\r|\n', 'split');

    u = '';
    nums = [];
    for k = 1:numel(lines)
        ln = strtrim(lines{k});
        if (isempty(ln)), continue; end
        if (ln(1) == '#')
            m = regexpi(ln, 'units\s*:\s*(hl|spl)', 'tokens', 'once');
            if (~isempty(m)), u = lower(m{1}); end
            continue
        end
        ln = strrep(ln, '-', 'NaN');
        v = sscanf(ln, '%f').';
        nums = [nums v]; %#ok<AGROW>
    end

    if (isempty(u))
        error('qCLS_read_audiogram:units', ...
              '%s has no "# units: HL" or "# units: SPL" line', f);
    end
    if (numel(nums) ~= 10)
        error('qCLS_read_audiogram:count', ...
              '%s has %d thresholds, expected 10', f, numel(nums));
    end

    thr = nums; units = u;
end
