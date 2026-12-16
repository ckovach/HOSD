function [msk,badwin,info] = edf_outlier_mask(me,A,wgt)

% [msk,badwin,info] = edf_outlier_mask(me,A,[wgt])
%
% Flag the entries of the per-window polyspectral products that dominate
% the average at their coefficient, by the effective sample size (EDF) of
% the amplitude-weighted average (Kovach 2017, "A biased look at phase
% locking", eq. 20). With the awplv normalization the polycoherence B/D at
% a coefficient is a weighted mean of unit phasors over windows t, with
% weights w_t = |X(f1) ... X(fK)| (the magnitude of the window's product),
% and
%
%     EDF = (sum_t w_t)^2 / sum_t w_t^2
%
% is its effective number of samples (the bias term sqrt(BIASnum)/D of the
% polycoherence is 1/sqrt(EDF)). Removing window t changes it by
%
%     dEDF_t = (S1 - w_t)^2 / (S2 - w_t^2) - S1^2 / S2,
%     S1 = sum_t w_t,  S2 = sum_t w_t^2,
%
% which is large and positive when window t carries a large share of the
% weight: for many windows dEDF ~ (c r)^2 - 2 c r with r = w_t / mean(w)
% and c = EDF / N, so a window whose product is ten times the mean shrinks
% the EDF by about ten effective samples whatever N is. An entry is flagged
% when dEDF exceeds me.edf_outlier_threshold; the sums are updated without
% it and the test repeats on what is left (one dominating window hides the
% next) until nothing new is flagged. The threshold lies in [-1, Inf]
% (dEDF cannot fall below -1): 0 flags every entry whose removal raises
% the EDF at all; Inf disables the test.
%
% Trimming criterion (me.edf_outlier_min_fraction = f > 0). Before the
% dEDF test, at each coefficient the largest entries are removed in order
% of magnitude until the EDF of the rest is at least f times the number of
% non-zero entries N (none where the criterion already holds, and none
% where no number of removals meets it: info.never_met counts those). EDF/N is about 0.48 for products of three
% complex Gaussian magnitudes (order 3; 0.38 at order 4), so f well below
% that leaves noise untouched, and a waveform that alone dominates a
% coefficient is kept when it fills at least about a share f of the
% windows. Several outliers of similar size at one coefficient mask each
% other under the dEDF test (removing one leaves the others dominating, so
% the EDF falls); the trimming removes them together. The dEDF test then
% runs on what is left, if edf_outlier_threshold < Inf. With f = 0 and
% edf_outlier_threshold = Inf this function flags nothing.
%
% A window in which more than
% me.edf_outlier_window_fraction of the coefficients is flagged is flagged
% whole (badwin, and every entry of its column in msk): an event of
% interest, sparse and strong, dominates the coefficients of its own band
% and is kept at the others; a broadband artifact dominates most of them.
%
% Inputs:
%   A   - magnitudes of the products, nIs x nWindows (x nChannels), as
%         update_bispectrum forms them (|FFX|, NaN already set to 0); an
%         entry that is 0 is never flagged.
%   wgt - optional per-window weights (nWindows x 1, or nWindows x
%         nChannels), applied before the test: the weights
%         update_bispectrum sums with.
% Outputs:
%   msk    - logical, size of A: the flagged entries.
%   badwin - logical, 1 x nWindows x nChannels: windows flagged whole.
%   info   - struct with the threshold and fraction used, the number of
%            iterations, the number of entries flagged per iteration of the
%            dEDF test (nflag) and by the trimming (ntrim), the number of
%            coefficients at which the trimming criterion is never met
%            (never_met), the
%            EDF per coefficient before and after (edf0, edf1), the
%            fraction of coefficients flagged per window (frac), the
%            windows flagged whole (badwin), the largest dEDF per window
%            before any removal (maxshrink) and whether the iteration cap
%            was reached (capped).
%
% UPDATE_BISPECTRUM applies the mask (hosobject's and mvhosd's are the only
% callers), and GET_BLOCK drops the windows flagged whole before the
% alignment. MVHOSD/GET_BLOCK applies it to each channel's estimate: a window
% flagged whole on a channel is left out of that channel's filter and feature
% averages, and only a window flagged on every channel is dropped.
%
% See also HOSOBJECT/UPDATE_BISPECTRUM HOSOBJECT/GET_BLOCK MVHOSD/GET_BLOCK
%
% Copyright Christopher K. Kovach, University of Nebraska Medical Center 2026

    maxiter = 50;
    thr = me.edf_outlier_threshold;
    wfrac = me.edf_outlier_window_fraction;
    fmin = me.edf_outlier_min_fraction;
    trim = fmin > 0;
    if ~(thr < Inf) && ~trim
        % The rule is off: nothing is flagged, and no sum, EDF or dEDF is
        % formed.
        msk = false(size(A));
        badwin = false([1 size(A,2) size(A,3)]);
        info = struct('threshold',thr,'window_fraction',wfrac,'min_fraction',fmin,'iterations',0,'nflag',zeros(1,0), ...
            'ntrim',0,'never_met',0,'capped',false,'edf0',[],'edf1',[],'maxshrink',[],'frac',zeros(size(badwin)),'badwin',badwin);
        return
    end
    if nargin > 2 && ~isempty(wgt) && ~isscalar(wgt)
        if isvector(wgt)
            A = A.*reshape(abs(wgt),1,[]);          % one weight per window, along dim 2
        else
            A = A.*abs(permute(wgt,[3 1 2]));       % nWindows x nChannels -> 1 x nWindows x nChannels
        end
    end
    A2 = A.^2;
    S1 = sum(A,2);
    S2 = sum(A2,2);
    info = struct('threshold',thr,'window_fraction',wfrac,'min_fraction',fmin,'iterations',0,'nflag',zeros(1,0), ...
        'ntrim',0,'never_met',0,'capped',false);
    info.edf0 = S1.^2./S2;
    msk = false(size(A));
    % Trimming: per coefficient, the EDF after removing the j-1 largest
    % entries from the tail sums of the sorted magnitudes; the first rank at
    % which it reaches fmin*N gives the number removed.
    if trim
        info.maxshrink = max((S1-A).^2./(S2-A2) - info.edf0,[],1);
        [As,ord] = sort(A,2,'descend');
        T1 = flip(cumsum(flip(As,2),2),2);            % T1(:,j): sum of the entries from rank j on
        T2 = flip(cumsum(flip(As.^2,2),2),2);
        edfm = T1.^2./T2;                             % EDF after removing the j-1 largest
        edfm(T2 == 0) = 0;
        Nnz = sum(A > 0,2);
        ok = edfm >= fmin.*Nnz;
        [hasok,j] = max(ok,[],2);                     % first rank that meets the criterion
        m = (j - 1).*hasok;                           % entries removed; none where never met
        sz = size(A); sz(end+1:3) = 1;
        top = repmat(1:sz(2),[sz(1) 1 sz(3)]) <= m;   % in sorted order
        [ii,~,kk] = ndgrid(1:sz(1),1:sz(2),1:sz(3));
        msk(sub2ind(sz,ii(top),ord(top),kk(top))) = true;
        msk = msk & A > 0;
        info.ntrim = gather(sum(msk(:)));
        info.never_met = gather(sum(~hasok(:)));
        S1 = S1 - sum(A.*msk,2);
        S2 = S2 - sum(A2.*msk,2);
        A(msk) = 0; A2(msk) = 0;
        clear As ord T1 T2 edfm ok top ii kk
    end
    for it = 1:maxiter*(thr < Inf)
        edf = S1.^2./S2;
        % NaN where a coefficient has one window left: not flagged. A removed
        % entry, or one that was 0 to begin with, has a shrinkage of exactly 0
        % and is never flagged (with a threshold below 0, 0 would exceed it).
        shrink = (S1-A).^2./(S2-A2) - edf;
        if it == 1 && ~trim
            info.maxshrink = max(shrink,[],1);
        end
        new = shrink > thr & A > 0;
        info.nflag(it) = gather(sum(new(:)));
        info.iterations = it;
        if ~any(new(:))
            break
        end
        msk = msk | new;
        S1 = S1 - sum(A.*new,2);
        S2 = S2 - sum(A2.*new,2);
        A(new) = 0;
        A2(new) = 0;
        if it == maxiter
            info.capped = true;
            warning('hosobject:edf_outlier_mask:capped','EDF outlier flagging did not converge in %i iterations',maxiter)
        end
    end
    info.frac = mean(msk,1);
    badwin = info.frac > wfrac;
    if any(badwin(:))
        for ch = 1:size(A,3)
            msk(:,badwin(1,:,ch),ch) = true;
        end
        % the whole windows' remaining entries leave the sums too, so that
        % edf1 is the EDF of what is kept
        S1 = S1 - sum(A.*badwin,2);
        S2 = S2 - sum(A2.*badwin,2);
        info.frac = mean(msk,1);
    end
    info.edf1 = S1.^2./S2;
    info.badwin = badwin;
end
