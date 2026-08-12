function [mu, sd, muMAP] = qCLS_estimate(src, freq)
%QCLS_ESTIMATE  Category boundaries from a finished qCLS run.
%
%   [mu, sd, muMAP] = qCLS_estimate(src)
%   [mu, sd, muMAP] = qCLS_estimate(src, freq)
%
% src   a qCLS tracker, a testdata struct as saved by the app, or the path to
%       one of the .mat files in data/
% freq  frequency indices, default 1:Nfreqs
%
% mu     (Ncategories-1) x nfreq  boundary levels in dB SPL
% sd     the same size, the posterior standard deviation of each
% muMAP  what the maximum-likelihood model alone would have said
%
% The app saves the whole testdata struct and never computes an estimate; the
% code that would have is commented out. So this is where a run becomes a
% result, and it is the reason report() exists.
%
% mu is averaged over the 35 to 56 candidate anchor-frequency models rather
% than read from the most likely one. On 148 CLS2023 listeners that is worth
% 0.219 dB with the shipped prior and 0.245 dB with an audiogram prior, at
% t = 7.2 and 9.1. sd includes the disagreement between models, a between-
% model standard deviation of 2.18 dB that reading one model cannot see.
%
% muMAP is returned so an existing analysis can confirm what changed rather
% than having to trust that it did.

    if (ischar(src) || isstring(src))
        S = load(char(src));
        if (isfield(S,'testdata')), src = S.testdata; else, src = S; end
    end
    if (isstruct(src))
        if (~isfield(src,'qcls'))
            error('qCLS_estimate:src', 'struct has no qcls field');
        end
        src = src.qcls;
    end
    if (nargin < 2 || isempty(freq)), freq = 1:src.par.Nfreqs; end

    [mu, V, muMAP] = src.report(freq);
    sd = sqrt(max(V,0));
end
