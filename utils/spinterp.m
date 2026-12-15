
function [xout,X,XX] = spinterp(data, winN)

% [xout,X,XX] = spinterp(data,winN)
%
% Spectrum preserving interpolation. Interpolation is based on data
% auto-covariance to minimize spectral artifacts that otherwise arise from linear or polynomial interpolation. 
%
%Input:
%   data - N x p matrix with N samples from p channels and gaps indicated by NaNs
%   winN - Estimation window length in samples (default 512). With winN = 1 the
%          interpolation is purely spatial (see below).
%
%Output:
%   xout - Data with gaps interpolated. Samples that cannot be filled remain NaN (see below).
%   X    - segmented data of the last pass, standardized and tapered (winN*p x windows)
%   XX   - estimated covariance 
%
% SPINTERP fills gaps in data by interpolating according to the
% auto-covariance of data using the following steps:
%  1. Data are segmented into overlapping windows of length winN.
%  2. Data are tapered with a Hann window.
%  3. Cross-covariance is estimated by averaging over windows containing no gaps, each
%     position in the window centered by its mean mu over those windows.
%  4. For each segment containing one or more partial gaps, interpolation coefficients for the
%     missing timepoints are estimated from auto-covariance as beta = pinv(xx)*xy,
%     where xx is XX(~missing,~missing) and xy is XX(~missing,missing).
%  5. x(missing) = mu(missing) + beta'*(x(~missing) - mu(~missing)).
%  6. Interpolated values in overlapping segments are combined as a weighted average, weighted by the taper function.
%  7. To fill gaps that are longer than winN, the algorithm is repeated until no gaps remain,
%     until a pass fills no further sample, or through a maximum of 100 passes. Every pass uses
%     the standardization, the covariance and the means of the first.
%
% With winN = 1 the interpolation is purely spatial: XX is the p x p covariance of the
% channels over the samples at which no channel is missing, and each missing value is
% predicted from the channels present at the same sample. The coefficients are computed
% once for each combination of missing channels and applied to every sample with that
% combination, without segmenting or tapering the data, and the samples present are
% returned unchanged. The time grows in proportion to the number of samples, and the
% memory needed is a little more than two copies of the data besides the input, the output
% included. A longer window estimates a (winN*p) x (winN*p) covariance, solves a system of
% up to that size for each window with a gap in each pass, and needs about fifteen copies
% of the data.
%
% Samples that cannot be filled remain NaN. With winN = 1 these are the samples at which
% every channel is missing. With a longer window they are the parts of a gap in every
% channel that 100 passes do not reach (each pass extends the fill by about winN/2 samples
% from either side) and missing samples at the ends of the record where no window has a
% nonzero taper weight: the first sample and, at the end, up to ceil(winN/2) samples.
% The taper is zero at both ends of a window, so winN = 2 fills nothing and winN = 3 only
% every other sample.
%
% Each channel is scaled by its standard deviation over the samples present and centered over
% the samples the covariance is estimated on: with winN = 1 the samples at which no channel is
% missing, with a longer window each position of the windows that contain no gap. Data that are
% exactly a combination of a few signals, plus an offset of each channel, are then filled
% exactly (to rounding) with winN = 1 wherever the channels present determine those signals. A
% channel with no data or no variance leaves no window free of gaps: XX is then zero and gaps
% are filled with the channel means (a channel without data stays NaN), so remove such
% channels first.

% C. Kovach 2024


if nargin < 2
    winN = 512;
end

maxiter = 100; %Maximum number of iteratoins.

iter = 0;

xout = data;
X = [];
XX = [];

nmissing = nnz(isnan(xout));

if nmissing > 0 && winN == 1
    [xout,X,XX] = spinterp_spatial(data, nargout > 1);
    return
end

est = [];
while nmissing > 0 && iter < maxiter
    [xout,X,est] = spinterp_iter(xout, winN, est);
    iter = iter+1;

    nleft = nnz(isnan(xout));
    if nleft == nmissing
        break %This pass filled nothing, nor would the next.
    end
    nmissing = nleft;
end
if ~isempty(est)
    XX = est.XX;
end



function [xout,X,est] = spinterp_iter(data, winN, est)

%Spectrum preserving interpolation. EST holds what the first pass estimates (each channel's
%mean and standard deviation, the covariance XX and the mean mu of each window position over the
%windows without a gap); every later pass uses it.

do_overlap = true;



missing_data = isnan(data);

if do_overlap
    winstep = ceil(winN/2);
else
    winstep = winN;
end

[T,tt] = chopper([0 winN-1],0:winstep:length(data)-winN,1,length(data));


if isempty(est)
    est.m = nanmean(data);
    est.sd = nanstd(data);
end
m = est.m;
sd = est.sd;

data = (data-m)./sd;

if size(data,2)>1
    T = permute(T,[1 3 2]) +(0:size(data,2)-1)*size(data,1);
    T = reshape(T,size(T,1)*size(T,2),size(T,3));
end

X = data(T);
missing = isnan(X);
hasmissing = any(missing);

if do_overlap
    W = repmat(hann(winN),size(data,2),1)*ones(1,size(T,2));
else
    W = 1;
end
X = X.*W;

if ~isfield(est,'XX')
    %Covariance over the windows without a gap, each position centered over them, so that the
    %prediction is the regression fitted on those windows.
    if any(~hasmissing)
        est.mu = mean(X(:,~hasmissing),2);
    else
        est.mu = zeros(size(X,1),1);
    end
    Xc = X(:,~hasmissing)-est.mu;
    est.XX = Xc*Xc'/max(sum(~hasmissing),1);
    clear Xc
end
XX = est.XX;
mu = est.mu;


missi = find(hasmissing & ~all(isnan(X)));
xinterp = X;
for k = 1:length(missi)
    
    xmiss = isnan(X(:,missi(k)));
    
    xx = XX(~xmiss,~xmiss);

    xy = XX(~xmiss,xmiss);
    
    tol = 1e-6*max(size(xx));

    beta = pinv(xx,tol)*xy;

    missval = mu(xmiss) + beta'*(X(~xmiss,missi(k))-mu(~xmiss));
    
    xinterp(xmiss,missi(k)) = missval;
end


if do_overlap
    ism = any(ismember(T,T(:,missi))); %Need to include all indices 
    xout = data;
    wsum = zeros(size(data));
    for k = missi
        
       
        xout(T(missing(:,k),k)) = nansum([xinterp(missing(:,k),k),xout(T(missing(:,k),k))],2);
        wsum(T(missing(:,k),k)) = wsum(T(missing(:,k),k)) + W(missing(:,k),k);

    end
    unq = unique(T(missing));
    xout(unq) = xout(unq)./wsum(unq);

else

    xout = data;
    xout(T(:)) = xinterp(:);
end

xout = xout.*sd+m;


function [xout,X,XX] = spinterp_spatial(data, return_segments)

%Purely spatial interpolation (winN = 1): one solution for each combination of missing
%channels, applied to all samples with that combination.

m = nanmean(data);
sd = nanstd(data);

missing = isnan(data);
missing(:,~(sd>0)) = true; %No data or no variance: standardization is undefined, as in spinterp_iter.

%Rows are processed in blocks to bound the temporary copies.
blocksize = max(1,floor(2^22/size(data,2)));

%Covariance of the standardized channels over the samples at which none is missing, each channel
%centered over those samples, so that the prediction is the regression fitted on them. Without
%such samples XX stays zero, and the gaps are filled with the channel means.
complete = ~any(missing,2);
ncomplete = nnz(complete);
if ncomplete > 0
    s = zeros(1,size(data,2));
    for k = 1:blocksize:size(data,1)
        rows = k-1+find(complete(k:min(k+blocksize-1,end)));
        s = s + sum(data(rows,:),1);
    end
    m = s/ncomplete;
end
XX = zeros(size(data,2));
for k = 1:blocksize:size(data,1)
    rows = k-1+find(complete(k:min(k+blocksize-1,end)));
    z = (data(rows,:)-m)./sd;
    XX = XX + z'*z;
end
XX = XX/max(ncomplete,1);

%Samples with some but not all channels missing, grouped by the combination missing.
part = find(any(missing,2) & ~all(missing,2));
[combination,~,group] = unique(missing(part,:),'rows');
[group,order] = sort(group);
part = part(order);
last = [find(diff(group)); numel(group)];
first = [1; last(1:end-1)+1];

xout = data;
for k = 1:size(combination,1)

    xmiss = combination(k,:);

    xx = XX(~xmiss,~xmiss);

    xy = XX(~xmiss,xmiss);

    tol = 1e-6*max(size(xx));

    beta = pinv(xx,tol)*xy;

    for j = first(k):blocksize:last(k)
        rows = part(j:min(j+blocksize-1,last(k)));
        xout(rows,xmiss) = ((data(rows,~xmiss)-m(~xmiss))./sd(~xmiss))*beta.*sd(xmiss)+m(xmiss);
    end
end

for j = find(~(sd>0)) %A channel without variance keeps the samples it has.
    present = ~isnan(data(:,j));
    xout(present,j) = data(present,j);
end

if return_segments
    X = ((data-m)./sd)';
else
    X = [];
end
