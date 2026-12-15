function info = lowrank_feature(me,X,wmask)
% info = lowrank_feature(me,X,wmask)
%
% Replace the feature of a multivariate component (samples x 1 x channels)
% by a low-rank version, when the property LOWRANK_FEATURE is true.
%
% The feature is the mean of the component's aligned windows, and so it
% carries the residual of the background, with the background's spatial
% covariance. The filter suppresses the background, but its spatial weights
% are a backward model (w ~ inv(Sigma)*a), not the pattern of the source. The
% patterns are taken instead from the channels' cross-cumulants with the
% filter output, which a Gaussian background does not reach: A holds the
% first r principal patterns of those cross-cumulants (order 4,
% sum x(s+t)*(y(s)^3 - 3*var(y)*y(s)); order 3, sum x(s+t)*y(s)^2; lags up
% to half a window either way). The waveforms are read from the feature F
% (samples x channels) through the minimum-variance spatial filters with
% unit gain on those patterns, B = S\A, S the spatial covariance of the
% windows plus 5 % of its mean eigenvalue on the diagonal, and mapped back
% to the channels by the patterns:
%
%       F1 = F*B*inv(A'*B)*A'
%
% The rank r, from 1 to 3, comes from a sequential sign-flip test (RANK_RULE
% below): a further pattern is kept while its singular value exceeds what
% the recording's own noise gives once the patterns already kept are taken
% out.
%
% The feature is left as it is unless the filter's response to it survives
% the read to within a factor of two (RESPONSE_SHARE below, between 0.5 and
% 2). MVHOSD/RECONSTRUCT scales the reconstruction so that its filtered
% version matches the filter output; where the filter responds little to the
% low-rank feature, the reconstruction would be scaled up by one over that
% share. This happens when the first two cross-cumulant patterns are close
% and only one of them is read.
%
% X holds the component's windows (samples x windows x channels, as chopped
% and tapered by GET_BLOCK) and wmask the EDF rule's weights (or []).
%
% info is a struct:
%   rank       the rank of the stored feature (0: left as it is)
%   tested     the rank the test chose
%   share      the filter's response to the low-rank feature as a share of
%              its response to the feature (RESPONSE_SHARE)
%   singular   the singular values of the cross-cumulants (first three)
%   threshold  the test's thresholds for patterns 2, 3 (NaN: not tested)
%   blocks     the number of blocks of windows the test used
%
% See also MVHOSD, MVHOSD/GET_BLOCK

%C. Kovach 2026

    info = struct('rank',0,'tested',0,'share',NaN,'singular',[],'threshold',[],'blocks',0);
    F = gather(me(1).feature);
    sz = size(F);
    F = reshape(F,sz(1),[]);
    if size(F,2) < 2
        return
    end
    nb = min(60,floor(size(X,2)/4));
    [A,Gb] = cumulant_pattern(me,X,wmask,nb);
    [r,sv,thr] = rank_rule(Gb,3,0.05,200);
    A = A(:,1:r);
    Xr = reshape(gather(X),[],size(F,2));
    Xr = Xr(~any(isnan(Xr),2),:);
    S = Xr'*Xr/size(Xr,1);
    S = S + 0.05*trace(S)/size(S,1)*eye(size(S,1));
    B = S\A;
    F1 = ((F*B)/(A'*B))*A';
    kept = response_share(me,F,F1);
    info.tested = r;
    info.share = kept;
    info.singular = sv(1:min(3,end))';
    info.threshold = thr(2:end);
    info.blocks = nb;
    if ~(kept >= 0.5 && kept <= 2)
        return
    end
    info.rank = r;
    me(1).feature = reshape(F1,sz);

end


function [A,Gb] = cumulant_pattern(me,X,wmask,nblocks)
% The principal patterns (orthonormal columns, one per channel) of the
% cross-cumulants of each channel's windows with the filter output, over
% lags up to half a window either way (circular within the window). Gb holds
% the cross-cumulants summed within each of nblocks runs of consecutive
% windows (lags x channels x blocks); their sum over the blocks is the matrix
% the patterns are taken from.

    y = gather(me(1).apply_mvfilter(X,false,false,wmask));   % samples x windows
    X = gather(X);
    n = size(X,1);
    N = size(y,1);
    X(end+1:N,:,:) = 0;
    if ~isempty(wmask)
        X = X.*wmask;
    end
    keep = ~any(isnan(y),1) & ~any(any(isnan(X),1),3);
    y = y(:,keep);
    X = X(:,keep,:);
    y = y - mean(y(:));
    X = X - mean(mean(X,1),2);
    s2 = mean(y(:).^2);
    switch me(1).order
        case 4
            q = y.^3 - 3*s2*y;
        case 3
            q = y.^2;
        otherwise
            error('mvhosd:lowrank_feature:order','The low-rank feature is defined for orders 3 and 4.')
    end
    hl = floor(n/2);
    rows = [1:hl+1, N-hl+1:N];
    nw = size(X,2);
    C = size(X,3);
    nblocks = max(1,min(nblocks,nw));
    edges = round(linspace(0,nw,nblocks+1));
    FQ = conj(fft(q));
    Gb = zeros(numel(rows),C,nblocks);
    for b = 1:nblocks
        for w0 = edges(b)+1:200:edges(b+1)       % (200 windows at a time bound the memory)
            w = w0:min(w0+199,edges(b+1));
            g = sum(real(ifft(fft(X(:,w,:)).*FQ(:,w))),2);
            Gb(:,:,b) = Gb(:,:,b) + reshape(g(rows,1,:),numel(rows),C);
        end
    end
    [~,~,A] = svd(sum(Gb,3),'econ');

end


function kept = response_share(me,F,F1)
% The share of the filter's response to the feature F that its low-rank
% version F1 keeps: <y1,y>/<y,y>, with y and y1 the filter's outputs for a
% window that holds F and for one that holds F1. Where the read isolates the
% source's part of F, this is the share of the filter output's covariance
% with the input that comes through the source's patterns; the rest is
% background that passes the filter.

    n = me(1).bufferN;
    W = cat(2,reshape(F,size(F,1),1,[]),reshape(F1,size(F1,1),1,[]));   % samples x 2 windows x channels
    W(end+1:n,:,:) = 0;
    y = gather(me(1).apply_mvfilter(W(1:n,:,:),false,false));
    kept = (y(:,2)'*y(:,1))/(y(:,1)'*y(:,1));

end


function [r,s,thr] = rank_rule(Gb,rmax,alpha,J)
% The number of cross-cumulant patterns that stand above the recording's own
% noise, from 1 to rmax, by a sequential sign-flip test. Gb holds the
% cross-cumulants of blocks of consecutive windows (lags x channels x
% blocks); G, their sum, has singular values s. For k = 2, 3, ...: the first
% k-1 singular pairs of G are projected out of every block; the blocks'
% residuals are summed J times with independent random signs, which keeps
% their covariance over lags and channels and removes whatever they have in
% common; thr(k) is the (1-alpha) quantile of the largest singular value of
% those sums. Pattern k is kept if s(k) > thr(k), and the test stops at the
% first that is not. The first pattern is always kept: whether the component
% itself stands above noise is another question (the filter was fit to the
% same windows). The signs come from a stream of their own, so the result is
% the same every time and the caller's random stream is untouched.

    G = sum(Gb,3);
    [U,S,V] = svd(G,'econ');
    s = diag(S);
    nb = size(Gb,3);
    rmax = min([rmax,numel(s),nb-1]);
    thr = nan(1,max(rmax,1));
    r = 1;
    rs = RandStream('mt19937ar','Seed',1);
    for k = 2:rmax
        Pu = U(:,1:k-1);
        Pv = V(:,1:k-1);
        Rb = Gb - pagemtimes(Pu,pagemtimes(Pu',Gb));
        Rb = Rb - pagemtimes(pagemtimes(Rb,Pv),Pv');
        Z = reshape(Rb,[],nb)*sign(rand(rs,nb,J)-0.5);
        null = zeros(J,1);
        for j = 1:J
            null(j) = norm(reshape(Z(:,j),size(G)));
        end
        null = sort(null);
        thr(k) = null(ceil((1-alpha)*J));
        if s(k) > thr(k)
            r = k;
        else
            break
        end
    end

end
