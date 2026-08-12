function par = qCLS_setup(audiogram, units, varargin)
%QCLS_SETUP  qCLS_config with the prior conditioned on an audiogram.
%
%   par = qCLS_setup()                     stock prior, identical to qCLS_config
%   par = qCLS_setup(thr, 'hl')            prior conditioned on the audiogram
%   par = qCLS_setup(thr, 'hl', 'fit_beta', true)
%
% audiogram  1x10 thresholds at 250 500 750 1000 1500 2000 3000 4000 6000
%            8000 Hz, NaN where not measured, or [] for none
% units      'hl' or 'spl'. Required whenever an audiogram is given.
%
% Any further name/value pairs are written onto par, so a caller can switch
% on fit_beta or override anything else in one place.
%
% This exists so that wiring the app is a one-line change. Replacing
%
%     app.testdata.qcls_par = qCLS_config();
%
% with
%
%     app.testdata.qcls_par = qCLS_setup(thr, 'hl');
%
% is the whole edit, with no new UI components and nothing to keep in sync
% with the App Designer model. Where the audiogram comes from is a separate
% decision; with no arguments this returns exactly what qCLS_config returns,
% so the substitution is safe before that decision is made.
%
% Conditioning the prior is worth 0.396 dB, SE 0.116, t = 3.4, on 148
% listeners. The stock prior is [40 90 110] +/- 10 dB at every frequency, the
% same for normal hearing and for a 70 dB loss.

    transducer = '';
    for k = 1:2:numel(varargin)
        if (strcmpi(varargin{k}, 'transducer'))
            transducer = varargin{k+1};
            varargin(k:k+1) = [];
            break;
        end
    end

    par = qCLS_config();

    if (nargin >= 1 && ~isempty(audiogram))
        if (nargin < 2 || isempty(units))
            error('qCLS_setup:units', ...
                  'units must be given as ''hl'' or ''spl'' when an audiogram is supplied');
        end
        % transducer, if given, is consumed here rather than written onto par
        [mu, sd] = qCLS_audiogram_prior(audiogram, units, par.Nfreqs, [], transducer);
        par.phi_prior_mu  = mu;
        par.phi_prior_std = sd;
    end

    for k = 1:2:numel(varargin)
        par.(varargin{k}) = varargin{k+1};
    end
end
