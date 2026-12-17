 function [A,B,makeplot] = get_block(me,in,maxiter,makeplot,segment,compno,initialize)

      %Process a block of data. 
      
      if nargin < 6 || isempty(compno)
          compno = 1;
      end
      if nargin < 5 || isempty(segment)
          segment = [];
      end
      if nargin < 7 || isempty(initialize)
          initialize = true;
      end
      if nargin < 4 || isempty(makeplot)
          makeplot = true;   
      end
      if (islogical(makeplot) && makeplot) && (isa(in,'gpuArray') || me(1).use_gpu)
          fprintf('\nOnline plotting is disabled in GPU mode...')
          makeplot = false;
      end      
      if nargin < 3 || isempty(maxiter)
          maxiter = 25;
      end
      if size(in,2) > 1 && size(in,3) ==1
           in = permute(in,[1 3 2]);
      end

      if size(in,2) == 1 && size(in,3) == 1
          % One channel (a record): there is nothing to weight across
          % channels, and the estimate is the univariate one. HOSOBJECT/
          % GET_BLOCK fits a hosobject copy and its state is taken over, so
          % the filter, feature and HOS are those of the univariate fit of
          % the same record; the static ICA (do_static_ica) does not apply.
          % (The estimate below differs from it on one channel: it does not
          % center filter and feature as HOSOBJECT/GET_BLOCK does, and the
          % static ICA skips the odd-order sign check and rescales the
          % filter by its one weight.) The segment it returns holds the
          % windows the fit kept (without those with NaNs or dropped by the
          % EDF outlier rule), and the next component starts from them, as
          % in the univariate chain.
          h = hosobject(me(1));
          [A,B,~,~,segment,makeplot] = h.get_block(in,maxiter,makeplot,segment,compno,initialize);
          mc = ?hosobject;
          P = mc.PropertyList;
          P = P(~[P.Dependent] & ~[P.Constant]);
          for k = 1:length(P)
              me(1).(P(k).Name) = h.(P(k).Name);
          end
          me(1).projection = 1;
          if length(me)>1
              xrec = me(1).xrec(in);
              [A2,B2] = me(2:end).get_block(in-xrec,maxiter,makeplot,segment,compno+1,initialize);
              A = cat(3,A,A2);
              B = cat(3,B,B2);
          end
          return
      end

      if all(isnan(in))
          A = [];
          B = [];
          return
      end

        nfp = 0;
        nchan = size(in,3);
        isn = any(isnan(in),3);

        if size(in,2)==1
            % The NaN indicator is not tapered: the taper is 0 at a window's
            % first and last samples, and a NaN there would be missed.
            [isn,~,segment] = me(1).chop_input(isn,false,[],segment);
            discard = any(isn);
            if any(discard)
                fprintf('\n%i windows (%0.1f%%) contain nans and will be discarded.',sum(discard),mean(discard)*100)
                segment.wint = segment.wint(~discard);               
            end
            me(1).segment = segment;
        else
            discard = any(isn);
            if any(discard)
                fprintf('\n%i windows (%0.1f%%) contain nans and will be discarded.',sum(discard),mean(discard)*100)
                in = in(:,~discard,:);   % (windows x channels on dimensions 2 and 3)
            end
        end
        if ~isempty(segment)
             X = zeros(me(1).buffersize,length(segment.wint),nchan);
        elseif size(in,1)==me(1).buffersize
            X =in;
        end
        if me(1).use_gpu
            try 
                X = gpuArray(X);
            catch err
                warning(err.identifier,'GPU error: %s\nUse of GPU is disabled',err.message)
                for k = 1:length(me)
                    me(k).use_gpu = false;
                end
            end
        end
        Gpart = X;
        edfrule = (me(1).edf_outlier_threshold < Inf || me(1).edf_outlier_min_fraction > 0) && me(1).do_bsp_update;
        if edfrule && isempty(segment)
            if compno == 1   % (once, not for every component)
            warning('mvhosd:get_block:edfNoRecord', ...
                ['The EDF outlier rule (edf_outlier_threshold = %g) does not apply to windows given directly: ', ...
                 'no HOS is estimated from them. Give a record (samples x channels) for the rule to apply.'], ...
                me(1).edf_outlier_threshold)
            end
            edfrule = false;
        end
        if ~edfrule && isstruct(segment) && isfield(segment,'edf_discarded')
            % (left by an earlier component of the chain: it indexes that
            % component's windows)
            segment = rmfield(segment,'edf_discarded');
        end
        einfo = cell(1,nchan);
        if ~isempty(segment) 
            for k = 1:nchan
                nfp=fprintf([repmat('\b',1,nfp),'\nComp. %i,estimating HOS for chan. %i'],compno,k)-nfp;
                X(:,:,k) = me(1).chop_input(in(:,:,k),true,0,segment);
                Gpart(:,:,k) = me(1).partial_delay_filt(X(:,:,k),true,true); 
                if edfrule
                    einfo{k} = me(1).edf_outlier_info;
                end
                if k==1 && nchan>1
                    % allocate the remaining channels (with one channel
                    % this would zero the channel just computed)
                    X(:,:,nchan)=0;
                    Gpart(:,:,nchan)=0;
                end
            end
        end

        %%% EDF outlier rule (see HOSOBJECT/EDF_OUTLIER_MASK and
        %%% MVHOSD/UPDATE_BISPECTRUM): each channel's HOS estimate has left out
        %%% its own flagged entries, and its windows flagged whole (badwin)
        %%% have zero weight in it. The rule acts on the HOS only: a window
        %%% flagged whole on channel k is masked out of channel k's partial
        %%% delay filter and feature averages, and of the summed filter output
        %%% that sets the window's delay and sign, through the weights
        %%% wmask = ~badwin (1 x windows x channels); the other channels keep
        %%% it. A window flagged on every channel is dropped, as in the
        %%% univariate fit. edf_outlier_info holds the channels along the third
        %%% dimension.
        wmask = [];
        if edfrule
            me(1).edf_outlier_info = cat_edf_info(einfo);
            ebad = me(1).edf_outlier_info.badwin;
            allbad = all(ebad,2);
            if any(allbad)
                error('mvhosd:get_block:edfChannelEmpty', ...
                    'The EDF outlier rule flags every window of channel %s of component %i: there is nothing left to estimate its filter from.', ...
                    mat2str(find(allbad(:))'),compno)
            end
            edfdrop = all(ebad,3);
            segment.edf_discarded = edfdrop;
            if any(edfdrop)
                fprintf('\n%i (%0.2f %%) Segments dominating the polyspectral average on every channel (EDF outlier rule) have been excluded',sum(edfdrop),100*mean(edfdrop))
                X = X(:,~edfdrop,:);
                Gpart = Gpart(:,~edfdrop,:);
                segment.wint = segment.wint(~edfdrop);
            end
            me(1).segment = segment;
            % (each channel's estimate left sumlr2 at its own count of
            % windows; the fit's count is that of the windows it keeps)
            me(1).sumlr2 = 1/numel(segment.wint);
            if any(any(ebad,3) & ~edfdrop)
                % some window is masked on some channels only
                wmask = double(~ebad(1,~edfdrop,:));
            end
        end

        me(1).use_adaptive_threshold=false;

        feature = window_mean(X,wmask);
        filterfft = window_mean(Gpart,wmask);
        if isnan(me(1).lag)
            me(1).lag = 1;
        end
        if me(1).subspace_dim > 0
%                     [u,l,v] = svds(squeeze(feature),me(1).subspace_dim);
            [u,l,v] = svds(squeeze(filterfft),me(1).subspace_dim);
%             me(1).feature = permute(squeeze(feature)*real(v),[1 3 2]);
            me(1).feature = permute(squeeze(feature),[1 3 2]);
            me(1).filterfft = permute(squeeze(filterfft)*v,[1 3 2]);
            me(1).projection = real(v);
        else
            me(1).feature = feature;
            me(1).filterfft = filterfft;
            me(1).projection = 1;
        end
%                 if me(1).do_static_ica >0
%                     for rep = 1:10
%                        [Xfilt,FXsh,sgn,mvXfilt] = me(:,1).apply_mvfilter(X,false,true);
%                        D = real(ifft(exp(1i*me(1).radw*me(1).delay)).*sgn);
%                        XFsh = real(ifft(fft(mvXfilt).*fft(D)));
%                      %  XFsh = XFsh(1,:,:);
%                        XFsh = XFsh(abs(me(1).sampt)<=ceil(me(1).buffersize/4),:,:);
%     %                    XFsh = XFsh./sqrt(nansum(nansum(XFsh.^2,3),2)); %Normalizing total energy in each window in order to reduce the tendency for the spatial weighting to collapse onto outliers
%                        mvxfrs = reshape(XFsh,size(XFsh,1)*size(XFsh,2),size(XFsh,3));
%                        Apica = pica(mvxfrs(~any(isnan(mvxfrs),2),:),1,me(1).order,ones(size(mvxfrs,2),1));
%                        me(1).G = me(1).G.*permute(Apica,[2 3 1]);
%                     end
%                 end

        if ~me(1).do_static_ica
            [A,B,makeplot] = me(1).align(X,Gpart,maxiter,makeplot,compno,wmask);
            % ALIGN leaves as the feature the mean of the windows as aligned
            % in its last iteration, before that iteration's filter update,
            % and stores it so that FEATURE returns it advanced by the lag.
            % As in HOSOBJECT/GET_BLOCK, the windows are aligned again with
            % the final filter and their mean is set through FEATURE, which
            % then returns it unshifted; for odd orders the filter is first
            % inverted if the skewness of its output is negative. The static
            % ICA branch below ends in the same realignment.
            [Xfilt,FXsh] = me(1).apply_mvfilter(X,false,true,wmask);
            if mod(me(1).order,2)~=0 && skewness(Xfilt(:))<0
                me(1).G = -me(1).G;
                [~,FXsh] = me(1).apply_mvfilter(X,false,true,wmask);
            end
            A = real(ifft(FXsh));
            me(1).feature = window_mean(A,wmask);
        else
          niter = 0;
          while niter <= maxiter
             [A,B,makeplot,iter] = me(1).align(X,Gpart,min(maxiter,me(1).do_static_ica),makeplot,compno,wmask);
             niter = niter+me(1).do_static_ica;


             apvar=Inf;
             rep = 0;
%                  apa = 1;
            AA = 1;
             while apvar>1e-3 && rep <= 10
                   [xf,XF] = me(:,1).xfilt(A);
                   XF = XF(abs(me(1).sampt)<=me(1).buffersize/4,:,:);
                   % PICA's sample: the windows present on every channel,
                   % neither NaN nor masked on any channel by the EDF rule
                   keepw = ~any(isnan(sum(XF,3)),1);
                   if ~isempty(wmask)
                       keepw = keepw & all(wmask,3);
                   end
                   if ~any(keepw)
                       error('mvhosd:get_block:edfNoIcaSample', ...
                           ['Every window is masked on some channel by the EDF outlier rule, which leaves the static ICA ', ...
                            'no window present on every channel. Raise edf_outlier_threshold or set do_static_ica to 0.'])
                   end
                   XF = XF(:,keepw,:);
                   XF = reshape(XF,size(XF,1)*size(XF,2),size(XF,3));
                   Apica = pica(XF,1,me(1).order,ones(size(XF,2),1),[],false);
                   if me(1).subspace_dim ==0
                       me(1).G = me(1).G.*permute(Apica,[2 3 1]);
                   else
                       me(1).projection = Apica.*me(1).projection;
                   end
                   AA = AA.*Apica;

%                        apvar =var(Apica); 
                   apvar = mean((Apica-1).^2);%This converges to 1
%                        apa = apa.*permute(Apica,[2 3 1]);
                   rep=rep+1;
             end
%                      if me(1).subspace_dim ==0
%                          Gpart = Gpart.*permute(AA,[2 3 1]);
%                      end
             [~,FXsh] = me(:,1).apply_mvfilter(X,false,true,wmask);

              Xsh = real(ifft(FXsh));
              if me(1).subspace_dim == 0
                  me(1).feature = window_mean(Xsh,wmask);
                  Gpart = Gpart.*permute(AA,[2 3 1]);
              else
                  feature = squeeze(window_mean(Xsh,wmask));
                  delt = me(1).radw*me(1).delay;     
                  filterfft = window_mean((exp(-1i.*delt)).*Gpart,wmask);
%                           [v,l] = svds(me(1).projection,me.subspace_dim);
%                          [u,l,v] = svds(feature,me(1).subspace_dim);
%                              wgtfun = ifft(fft(feature).*abs(squeeze(filterfft)));
%                             [u,l,v] = svds(wgtfun,me(1).subspace_dim);                 
                   [u,l,v] = svds(squeeze(filterfft),me(1).subspace_dim);
                  me(1).feature = permute(feature,[1 3 2]);
%                   me(1).feature = permute(feature*real(v),[1 3 2]); 
                   me(1).projection = real(v);

%                    me(1).filterfft = permute(squeeze(filterfft)*v,[1 3 2]);
                   me(1).filterfft = permute(squeeze(filterfft)*v,[1 3 2]);
              end
              A = Xsh;
              if rep <2  && iter <3
                     break
              end
           end
        end
        me(1).lowrank_info = [];
        if me(1).lowrank_feature
            % the feature constrained to low rank before the component is
            % reconstructed and taken out of the next component's input
            me(1).lowrank_info = lowrank_feature(me,X,wmask);
        end
        % The fit of this component is done. What the object holds is gathered
        % here, before it is applied to the input (see HOSOBJECT/CLEANGPU).
        if isa(X,'gpuArray')
            me(1).cleangpu;
            if ~isa(in,'gpuArray')
                A = me(1).cleangpu(A);
                B = me(1).cleangpu(B);
            end
        end
        if size(A,4) ==1
            A = permute(A,[1 2 4 3]);
        end
%                  [~,xfilt] = me(1).xfilt(permute(zresid,[1 3 2]));

%                 if nk > 1 && skf(nk-1)< params.skewness_threshold && skf(nk)< params.skewness_threshold 
%                     fprintf('Skewness under %0.3f for the last 2 components... stopping at %i.',params.skewness_threshold,nk)
%                     return
%                 else
        if length(me)>1
            xrec = me(1).xrec(in);
             [A2,B2] = me(2:end).get_block(in-xrec,maxiter,makeplot,segment,compno+1,initialize);
            A = cat(3,A,A2);
            B = cat(3,B,B2);
        end

  end


function info = cat_edf_info(einfo)
% One edf_outlier_info from the channels' (cell array, one per channel), the
% channels along the third dimension: edf0 and edf1 coefficients x 1 x
% channels; frac, badwin and maxshrink 1 x windows x channels; iterations and
% capped 1 x 1 x channels; nflag 1 x iterations x channels, zero-padded.
    info = einfo{1};
    nit = max(cellfun(@(e) numel(e.nflag),einfo));
    nflag = zeros(1,nit,numel(einfo));
    for k = 1:numel(einfo)
        nflag(1,1:numel(einfo{k}.nflag),k) = einfo{k}.nflag;
    end
    info.nflag = gather(nflag);
    for f = {'iterations','capped','edf0','edf1','maxshrink','frac','badwin'}
        v = cellfun(@(e) e.(f{1}),einfo,'UniformOutput',false);
        info.(f{1}) = gather(cat(3,v{:}));
    end
end
