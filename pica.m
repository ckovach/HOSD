
function [UM,WM,A] = pica(X0,ncomp,ord,a0,dnl,verbose)

%[UM,WM,A] = pica(X0,ncomp,ord,a0,dnl,verbose)
%ICA through power iteration. This finds a series of projection that
%maximize the moment of a given order. By default the 4th moment is used, which 
%assumes all independent components are leptokurtic.

if nargin < 2 || isempty(ncomp)
    ncomp = size(X0,2);
end

if nargin < 3 || isempty(ord)
    ord = 4;
end

if any(isnan(X0(:)))
    isn = any(isnan(X0),2);
    fprintf('\nExcluding %i rows with NaNs (%0.1f%%)',sum(isn),mean(isn)*100);
    X0 = X0(~isn,:);
end
if nargin < 6 || isempty(verbose)
    verbose = true;
end

if ncomp > size(X0,2)
    ncomp = size(X0,2);
    warning('Number of components cannot exceed the dimensionality of X. Reducing ncomp to %i',ncomp);
end
dorand= nargin < 4 || isempty(a0);

maxiter = 500; %Maximum number of interation
iter_from_max = 100; %Maximum number of iterations to continue without increasing the objective above its running maximum. If the iteration stops without converging, the projection with the largest objective seen is returned.
%%

m0 = mean(X0);
R0 = cov(X0);
[u,l,v] = svd(R0);
WM = u*sqrt(l)*v';
% WM = R0^(.5);
Z0 = (X0-m0)*pinv(WM);

X = Z0;

if isnumeric(ord)
    nl = @(x)x.^ord;
    dnl = @(x)ord*x.^(ord-1);
elseif ischar(ord)
    switch ord
        case 'logcosh'
            nl = @(x)log(cosh(x));
            dnl = @(x)tanh(x);
    end
end

deflate = 1;
A = zeros(size(X0,2),ncomp,'like',X0);
for dim = 1:ncomp

    R = X'*X;
    Rinv = pinv(R);


    if dorand
        a0 = deflate*randn(size(X0,2),1);
    end
   
    tol = 1e-6;
    d = Inf;

    a = WM*a0;

    % cm = cumulant(X*a,ord);

    iter = 1;
    clear ds kt sk
    if verbose
        nfp = fprintf('\nComponent %i, ',dim);
    end
    % The best projection so far, judged by the objective the iteration
    % increases, abs(mean(nl(X*u))), on projections u of unit norm in the
    % space the iteration works in (the row space of X: for a later
    % component, the space the earlier ones left), as its steps are. The
    % starting projection is not: it is projected there and normalized.
    maxa = Rinv*(R*a);
    maxa = maxa./norm(maxa);
    maxobj = abs(mean(nl(X*maxa)));
    iter_at_max = iter;
    while d> tol && iter < maxiter

        r = X*a;


        if false && isnumeric(ord)
             rX = r.^((ord-2)/2).*X; 
             G = (rX'*rX)*Rinv;
        else
            rX = sign(r).*dnl(r).*X./(abs(r) +eps) ;
            G = (rX'*X)*Rinv;
        end
        anew = G'*a;
    %     
         anew = anew./norm(anew);
        d = norm(anew-a);
        obj = abs(mean(nl(X*anew)));
        if obj > maxobj
            iter_at_max = iter;
            maxobj = obj;
            maxa = anew;
        end
        if iter-iter_at_max  > iter_from_max
            iter = maxiter;
            if verbose
                fprintf('\nThe objective has not increased in %i iterations. Stopping early.',iter_from_max)
            end
        end
    %     cm(iter+1) = cumulant(X*anew,4);
    %     if cm(iter+1)>cm(iter)
            a = anew;
    %     else
    %         d=-Inf;
    %     end
    %     ds(iter)=d;
    %     kt(iter) = kurtosis(r);
    %     sk(iter) = skewness(r);
       iter = iter+1;
    end
    if d > tol
        % Stopped without converging (no increase in iter_from_max
        % iterations, or maxiter reached): keep the best projection seen,
        % not the last one.
        a = maxa;
    end
    r = X*a;
    sgn = sign(nansum(nl(r)));
    a = sgn*a; %Enforce positivity of the objective function extremum.
    A(:,dim) = a;   
    %%
    deflate = deflate*(eye(size(X,2))-a*a');
     X = X*deflate;
     if verbose
         r = sgn*r; % (the output of the projection returned)
         switch ord
            case 3
                 nfp = fprintf('  iter %i, final skewness: %0.1f',iter,cumulant(r,ord));
            case 4
                nfp = fprintf('  iter %i, final ex. kurtosis: %0.1f',iter,cumulant(r,ord));
            otherwise
                if ischar(ord)
                    nfp = fprintf('  iter %i, final mean %s: %0.3g',iter,ord,mean(nl(r)));
                else
                    nfp = fprintf('  iter %i, final ex. %ith order cumulant: %0.1f',iter,ord,cumulant(r,ord));
                end
       
         end
     end
            
end

UM = pinv(WM)*A;
UM = UM.*sign(mean(dnl(X0*UM)));
