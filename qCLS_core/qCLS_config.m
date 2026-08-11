function par = qCLS_config()

    % Model settings
    par.Ncategories = 11;   % the number of response categories
    par.Nfreqs = 9;    % the number of frequency bands
    par.kfreqs = 4;     % subset of candidate sites for as anchor points for models
    par.beta = .5;      % psychometric-function slope for the candidate model

    % Estimate the slope rather than holding it fixed. With fit_beta true,
    % log(beta) is appended to phi and the same Kalman filter that tracks the
    % category boundaries tracks it too, one value per listener; par.beta is
    % then only the starting point. Default false, so behavior is unchanged
    % unless it is switched on.
    %
    % One slope per listener, not one per frequency and not one per category:
    % at 100 trials the boundaries are already the limiting quantity. The
    % prior is the distribution of mean log|slope| over the 148 listeners of
    % coeff_tenfrq_v2, beta 0.332 with a 5th to 95th percentile range of 0.20
    % to 0.55.
    par.fit_beta = false;
    par.beta_prior_mu  = -1.1028;   % log units
    par.beta_prior_std =  0.3039;   % between-listener sd of log beta
    par.lambda = .1;    % psychometric-function lapse rate, i.e. the probability of time that the listener would generate a random response
    
    % the piece-wise linear model of loudness growth, assuming the same
    % prior for all frequencies, independence among frequencies. The
    % function parameters are the levels in dB SPL associated with the lowest,
    % middle, and top response categories.
    par.phi_prior_mu = [repmat([40, 90, 110],par.Nfreqs,1)];   %the means of the posterior parameter distribution
    par.phi_prior_std = [10, 10, 10];   %the standard deviations of the posterior parameter distribution
    
    % stimulus parameter
    par.x_lim = [1, 0 ; par.Nfreqs, 110];    % the two columns are for frequency index and level
    par.Lclearance = 0.1;
    par.fclearance = 0.1;
    
    par.likelihood_exp = 0.95; % for likelihood update
    par.diffusion = 0.01;  % diffusion factor for Kalman filtering
end