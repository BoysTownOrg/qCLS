function [mu, sd] = qCLS_audiogram_prior(thr, units, nfreqs, hypfile, transducer)
% QCLS_AUDIOGRAM_PRIOR  Prior for phi conditioned on the audiogram.
%
%   [mu, sd] = qCLS_audiogram_prior(thr, units, nfreqs)
%
% thr     1x10 audiometric thresholds at 250 500 750 1000 1500 2000 3000
%         4000 6000 8000 Hz, NaN where not measured, or [] for none
% units   'hl' or 'spl'. REQUIRED. See the warning below.
% nfreqs  BAP frequency bands, default 10
%
% mu, sd  nfreqs x 3, the prior mean and standard deviation of phi: the
%         levels of the lowest, middle and top category boundary, which
%         calc_alpha anchors its pchip on at boundary indices 1, 5 and 10.
%
% qCLS_config supplies [40 90 110] +/- 10 dB at every frequency, the same
% prior for a listener with normal hearing and one with a 70 dB loss. An
% audiogram is measured before loudness scaling begins and predicts the CU5
% boundary to about 10 dB, so ignoring it discards the best information
% available at no cost. On 148 CLS2023 listeners replaying recorded
% responses, conditioning the prior on the audiogram is worth 0.396 dB,
% SE 0.116, t = 3.4, better in 89 of 148.
%
% UNITS ARE NOT OPTIONAL. The regressions in cls_prior_hyper.mat were fitted
% against thresholds in dB SPL. A clinic holding dB HL and passing it
% unconverted shifts the prior by the RETSPL, 30 dB at 250 Hz and 19 at 500.
% That is larger than the residual scatter the prior is built on, so it would
% not fail loudly; it would quietly bias the low frequencies. Hence there is
% no default.
%
% Where a threshold is missing the prior falls back per frequency to that
% boundary's distribution over the cohort, which is the same population with
% the audiogram integrated out rather than replaced by a guess.

    if (nargin < 2 || isempty(units))
        error('qCLS_audiogram_prior:units', 'units must be given as ''hl'' or ''spl''');
    end
    if (nargin < 3 || isempty(nfreqs)), nfreqs = 10; end
    if (nargin < 4 || isempty(hypfile))
        hypfile = fullfile(fileparts(mfilename('fullpath')), 'cls_prior_hyper.mat');
    end
    H = load(hypfile, 'cuk', 'cuk0');

    if (isempty(thr)), thr = nan(1,10); end
    thr = thr(:).';
    % RETSPL depends on the transducer and the difference is not small:
    % inserts sit about 10 dB below supra-aural at 250 Hz, where the
    % regression of CU5 on threshold is steepest at 0.778. Reading dB HL
    % measured on inserts through a supra-aural table shifts the
    % low-frequency prior by more than the scatter it is built on.
    %
    % 'legacy' is the table that used to be hardcoded here and is the
    % default, so behavior is unchanged unless a transducer is named.
    %
    % VERIFY BEFORE CLINICAL USE. The other rows are nominal published
    % values, supplied so the mechanism is usable, not as a substitute for
    % the calibration in force. They must match RETSPL_TABLE in qcls_core.c
    % of neeste/qCLS-web exactly, or the MATLAB and WebAssembly paths will
    % disagree about the prior.
    %          250   500   750  1000  1500  2000  3000  4000  6000  8000
    R.legacy = [30.0 19.0 12.0 10.0  9.0 15.0 15.5 13.0 13.0 14.0];
    R.tdh39  = [25.5 11.5  8.0  7.0  6.5  9.0 10.0  9.5 15.5 13.0];
    R.tdh49  = [26.5 13.5  8.5  7.5  7.5 11.0  9.5 10.5 13.5 13.0];
    R.er3a   = [14.0  5.5  2.0  0.0  2.0  3.0  3.5  5.5  2.0  0.0];
    R.hda200 = [30.5 18.0 17.0 16.5 16.0 16.0 14.0 16.0 21.0 15.5];

    if (nargin < 5 || isempty(transducer)), transducer = 'legacy'; end
    transducer = lower(transducer);
    if (~isfield(R, transducer))
        error('qCLS_audiogram_prior:transducer', ...
              'unknown transducer ''%s''; one of: %s', ...
              transducer, strjoin(fieldnames(R)', ', '));
    end
    retspl = R.(transducer);
    switch lower(units)
        case 'hl',  thr = thr + retspl(1:numel(thr));
        case 'spl'  % already
        otherwise,  error('qCLS_audiogram_prior:units', 'units must be ''hl'' or ''spl''');
    end

    kcat = [1 5 10];              % boundaries calc_alpha anchors on
    mu = zeros(nfreqs,3); sd = zeros(nfreqs,3);
    for f = 1:nfreqs
        g = min(f,10);
        for j = 1:3
            b  = squeeze(H.cuk (g,kcat(j),:)).';   % [intercept slope residual]
            b0 = squeeze(H.cuk0(g,kcat(j),:)).';   % [mean sd], audiogram unknown
            if (isfinite(thr(g)) && all(isfinite(b)))
                mu(f,j) = b(1) + b(2)*thr(g);
                sd(f,j) = b(3);
            elseif (all(isfinite(b0)))
                mu(f,j) = b0(1);
                sd(f,j) = b0(2);
            else
                dflt = [40 90 110];
                mu(f,j) = dflt(j); sd(f,j) = 20;
            end
        end
        mu(f,:) = min(max(mu(f,:), -5), 120);
        mu(f,2) = max(mu(f,2), mu(f,1)+5);
        mu(f,3) = max(mu(f,3), mu(f,2)+5);
    end
end
