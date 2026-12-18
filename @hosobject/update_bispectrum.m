function FFXpart = update_bispectrum(me,FXs,initialize)
            
    % Right now this updates HOS in chunks with temporal decay weighting
    % applied serially across chunks. That is, HOS is computed as a weighted
    % average of the simple within-chunk average and the prior value,
    % where weighting is determined by the integral of the serial weight
    % for the chunk.

    if ~iscell(FXs)
        FXs  = {FXs};
    end

    m = size(FXs{1},2);

    if nargin < 3 || isempty(initialize)
        initialize = false;
    end
    if ~isempty(me.cumulant_correction) && ~initialize
        error('hosobject:cumulant_correction:online', ...
            ['The cumulant correction is estimated from a block of windows (initialize = true); ', ...
             'it is not available for online updates. Set cumulant_correction to [].'])
    end


    if isempty(FXs{1})
        return
    end

       %%% Adjust for lag
    dt = atan2(imag(me.lag),real(me.lag))/(2*pi)*me.fftN;
    if isa(FXs{1},'gpuArray')
        delt = gpuArray(me.radw)*gpuArray(dt);
    else
        delt = me.radw*dt;
    end
    delt(isnan(delt))=0;
    for k = 1:length(FXs)
        FXs{k} = repmat(exp(-1i*delt),1,size(FXs{k},2)).*FXs{k};
    end

    if length(FXs) == me.order
        FX = FXs{me.order};                
    elseif length(FXs)>1 && length(FXs)<me.order
        FXs = [FXs(ones(1,me.order-length(FXs)-1)),FXs,FXs(1)]; 
        FX = FXs{1};
    else
        FX = FXs{1};
    end

%             Xwin = Xin.*me.win;
%             FX = fft(Xwin);
   % FFX = 1;
%            FFXpart = ones([size(me.freqindx.Is,1),size(FX,2),me.order]);
    FFX = conj(FX(me.freqindx.Is(:,me.order),:,:));

    FFXpart = {};
    FFXpart(1:me.order-1) = {FFX};
    FFXpart{me.order} = ones(size(FFX),'like',FFX);

    for k = me.order-1:-1:1
        if k>length(FXs)
            FX = FXs{1};
        else
            FX = FXs{k};
        end
        FXk = FX(me.freqindx.Is(:,k),:,:);
        for kk = setdiff(1:me.order,k) %%% Need multiple me.order symmetry regions for avg. partial cross-polyspectra
            FFXpart{kk} = FFXpart{kk}.*FXk;
        end
        FFX = FFX.*FXk;
    end

    if isempty(me.sampweight)
%                 wgt = ones(size(FFX,2),1)/size(FFX,2);
         if me.integrated_magnitude_normalization
            ims = squeeze(nansum(abs(FFX)));
            wgt = 1./(ims+nanmean(ims(:)).*1e-6);
            wgt(isnan(wgt))=0;
         else
             wgt = ~any(sum(isnan(FFX),3))'/sum(~any(sum(isnan(FFX),3)));
         end
    end
    for kk =1:me.order
            FFXpart{kk}(isnan(FFXpart{kk})) = 0;
    end
    FFX(isnan(FFX)) = 0;

    %%% EDF outlier rejection (see EDF_OUTLIER_MASK): entries that dominate
    %%% the average at their coefficient are left out of the HOS estimate
    %%% and of the window's partial delay filter (FFXpart); a window flagged
    %%% whole gets zero weight.
    edfdrop = false(1,size(FFX,2));
    emsk = false(size(FFX));
    if me.edf_outlier_threshold < Inf || me.edf_outlier_min_fraction > 0
        [emsk,ebad,einfo] = me.edf_outlier_mask(abs(FFX),wgt);
        me.edf_outlier_info = einfo;
        if any(emsk(:))
            FFX(emsk) = 0;
            for kk = 1:me.order
                FFXpart{kk}(emsk) = 0;
            end
        end
        edfdrop = any(ebad,3);
        if any(edfdrop)
            if isvector(wgt)
                wgt(edfdrop) = 0;
                if ~me.integrated_magnitude_normalization
                    wgt = wgt./sum(wgt);
                end
            else
                wgt(edfdrop,:) = 0;
                if ~me.integrated_magnitude_normalization
                    wgt = wgt./sum(wgt,1);
                end
            end
        end
    end

%             BX = mean(FFX,2);
    BX = sum(FFX.*wgt',2);
    %%% Cumulant correction (see CUMULANT_CORRECTION_TERM): the products of
    %%% the listed lower-order cumulants, estimated from the same windows and
    %%% weights, are removed from the moment estimate. An entry flagged by the
    %%% EDF rule is left out of the lower-order moments at its coefficient too;
    %%% windows it drops have zero weight there. The normalization and the bias term below
    %%% are formed from each window's corrected product (the product less the
    %%% correction, in every window the correction is estimated from), of
    %%% which BX is the weighted sum: |B| <= D then holds by the triangle
    %%% inequality, as it does without the correction, and the bias term
    %%% describes the products the estimate is made of. BX itself is formed
    %%% as before.
    if ~isempty(me.cumulant_correction)
        [cc,wsum,used] = me.cumulant_correction_term(FXs,wgt,emsk);
        BX = BX - wsum.*cc;
        FFX(:,used) = FFX(:,used) - cc.*~emsk(:,used);
    end
    if any(edfdrop)
        XPSD = mean(abs(FX(:,~edfdrop,:)).^2,2);
    else
        XPSD = mean(abs(FX).^2,2);
    end
%             BXpart = mean(FFXpart,2);

    BX(end+1,1) = nan;
    XPSD(end+1,:) =nan;
%             BXpart(end+1,:) = 0;
    BXpart = {};
    for kk = 1:me.order
%                BXpart{kk} = mean(FFXpart{kk},2); 
       BXpart{kk} = sum(FFXpart{kk}.*wgt',2); 
       BXpart{kk}(end+1,:) = 0;
    end

    if initialize
        lradj = 1;
        fflr = 1;
        lrbias = 1;
        lr=1;
        me.sumlr = 1;
        me.sumlr2 = 1/size(FX,2);
        if any(edfdrop)
            me.sumlr2 = 1/sum(~edfdrop);
        end

    else
        [lradj,lr] = me.learningfunction(me.hos_learning_rate,m,me.hos_burnin);
         fflr = me.learningfunction(me.filter_adaptation_rate,m,me.filter_burnin);
%               fflr = (1-(1-me.filter_adaptation_rate)^m);
        %%% Adjust the learning rate according to the number of samples
        %%% in Xin, giving the sample weight the same total as if it
        %%% had been added serially.
         asympedf = 2./lr-1; %Asymptotic EDF

        lrbias = 1./asympedf*(1-(1-lr).^(2*m)); % "Learning rate" for the sum of squared weights in the bias term
        me.sumlr = me.sumlr*(1-lradj) + lradj;
        me.sumlr2 = me.sumlr2*(1-lr).^(2*m) + lrbias;
    end            
%     BX(isnan(BX))=0;
    me.B = (1-lradj)*me.B + lradj*BX;
%             me.Bpart = (1-fflr)*me.Bpart + fflr*BXpart;
     for kk = 1:me.order
        me.Bpart{kk} = (1-fflr)*me.Bpart{kk} + fflr*BXpart{kk};
     end
%     XPSD(isnan(XPSD))=0;
    me.PSD = (1-lradj)*me.PSD + lradj*XPSD;
%            me.sumlr2 = (me.sumlr2-1./asympedf)*(1-me.current_learning_rate).^(2*m) + lrbias;

    switch me.normalization
        case 'awplv'
%                     NX = mean(abs(FFX),2);
            NX = sum(abs(FFX).*abs(wgt)',2);
            NX(end+1,1,:) = 0;
%                     XbiasNum = sum(abs(FFX).^2,2)./m^2;
            XbiasNum = sum(abs(FFX).^2.*abs(wgt').^2,2);
            XbiasNum(end+1,1) = 0;
            XbiasNum(isnan(XbiasNum))=0;
            NX(isnan(NX))=0;
            me.BIASnum = me.BIASnum.*(1-lr).^(2*m) + lrbias*XbiasNum;
            me.D = (1-lradj)*me.D + lradj*NX+eps;

        case {'bicoh','bicoherence'}
            %This doesn't seem to have strictly correct symmetry
            % (It bounds the moment, not the moment less a cumulant
            % correction: with me.cumulant_correction set, |B| may exceed D.)
            XBCpart = mean(abs(FFXpart{1}).^2,2);
            XBCpart(end+1,1) = 0;
            XBCpart(isnan(XBCpart))=0;
            me.BCpart = (1-lradj)*me.BCpart + lradj*XBCpart;                    
            me.D = sqrt(me.BCpart.*me.PSD(me.freqindx.Is(:,1)))+eps;
    end

end