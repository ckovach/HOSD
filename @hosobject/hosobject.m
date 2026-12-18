
classdef hosobject < handle

    % Class implementing higher-order spectral filtering based on Kovach
    % and Howard 2019.
    %
    % Usage:
    %   To create a hos object
    %        hos = hosobject(order,N,sampling_rate,lowpass)
    %
    %   To fit the object to a block of data (offline mode)
    %        hos.get_block(data, [maxiter=50])
    %
    %   To add a segment of data in computing a running average (online mode):
    %        hos.get_input(data)
    %
    %   To initialize an M component decomposition:
    %        hos(M) = hosobject;
    %        hos.initialize(N,sampling_rate,lowpass)
    %
    % Inputs:
    %       HOS order - order (default = 3)
    %       N - buffer length in samples used to compute HOS
    %       sampling_rate - sample rate
    %       lowpass - lowpass cutoff
    %       data  -  input data in the form of samples x segments. If data
    %               is a single column vector it will be segmented into
    %               overlapping N point segments.
    %       maxiter - maximum iterations (default - 25)
    %
    % Outputs:
    %       hos.waveform - Recovered feature waveform(s)
    %       hos.filterfun - Feature detection filter(s)
    %       hos.bicoh  -  Bicoherence of the input signal (or polycoherence for orders > 3)
    %       xfilt = hos.apply_filter(data) - apply the detection filter to the data
    %       xthresh = hos.xthresh(data) - Thresholded signal used in the reconstruction.
    %       ximp = hos.ximp(data) - Suprathreshold samples (samples at which the feature is detected).
    %       xrec = hos.xrec(data) - Reconstructs the signal(s) associated with one or more features.
    %
    %
    %
    % Copyright Christopher K. Kovach, University of Iowa 2018-2023

    properties

       % HOS order (3=bispectrum, 4=trispectrum, etc.)
       order = 3;

       % Axis frequencies
       freqs

       % Power spectral density estimate
       PSD = 0;


       % Sampling rate of the input data
       sampling_rate = 1;

       % Normalization used in computing bi-(or poly-)coherence
       normalization = 'awplv';

       %HOS learning rate for online mode
       hos_learning_rate = .01;

       % Filter adaptation rate for online mode
       filter_adaptation_rate = .02;
%        learningrate = .02; % Asymptotic learning rate
       filter_burnin = 20;
       hos_burnin = 20;

        % Nunmber of window processed
       window_number = 0;

       % Default overlap between adjacent windows as the  proportion of step size to window width (poverlap = 1  is no overlap, poverlap = 2 interleaves a gap of 1 window duration between windows, etc.)
       poverlap = .5;

       do_update = true;
       do_bsp_update = true;
       do_wave_update = true;
       do_filter_update = true;
       do_CDF_update = true;


       power_iterate = false; %Refine estimates with power iteration

       % Give no weight in the detection filter to a coefficient whose
       % polycoherence lies below its bias term. The filter weights each
       % coefficient by the polycoherence less that term, which is negative
       % there: with false (the default) such a coefficient enters the filter
       % with its sign reversed, the more so the fewer windows carry it. About
       % half of the coefficients of noise lie below it. B, D and the
       % polycoherence are the same either way.
       zero_below_bias = false;

       % Automatically apply a circular shift to the filter and waveforms to center the energy in both
       adjust_lag = true;

       % A phasor representing the amount of circuglar shift added to the filter estimate according to angle (1 = no shift, +/-1i = max shift = buffersize/2)
       lag = 1;
       thresh = 0;
       threshtemp = 1;
       threshold_type = 'hard';
       threshold_order = [];
       keepfreqs

       % Use only the principal domain in the estimates
       pdonly = true;
       dat = [];

       %For odd orders, reject negative outliers beyond this value. This improves the ability to recover features in the presence of noise and interference from similar features with opposite sign.
       outlier_threshold = 5;
       fftN = 1024;
       regstat = [];
       regweight=[];
       sampweight = [];

       mask = [];  %Mask applied to HOS domain. Only computes coefficients where the value is true;
       diagonal_slice = false; %Only compute coefficients on slices where at least one Wi==Wj, if true. If an integer, n, require at least n equalities.
       %Matrices to integrate over all but 1st dimension of square form bicoherence, from the reduced form.
       Imats = {};
       Iconjmats = {};

       %Structure describing the segmentation of the input signal (if applicable)
       segment = struct('wint',[],'wintadj',[],'Trange',[],'fs',1,'discarded',[]);

       %(inverse) CDF is sampled at evenly spaced CDFupsample.*buffersize quantiles
       CDFupsample = 4;

        %Buffer for the CDF of the filter output and moments up to order
       CDFbuffer=[];
        use_adaptive_threshold = false;
          running_mean=0;
        running_ssq = 1;
        running_var = 1;

        % During iteration use positive peaks only. Default true
        % if mod(order,2)=1 and false if mod(order,2) = 0.
        check_sign = false;

        %Include regions with these signatures, given as absolute
        %difference between the number of positive and negative
        %frequencies.
        include_signatures = [];

        % Normalize each sample by its integrated magnitude spectrum to
        % suppress outliers.
        integrated_magnitude_normalization = false;

        % Leave-one-out EDF outlier rejection of the per-window polyspectral
        % products (see EDF_OUTLIER_MASK): an entry whose removal would raise
        % the effective sample size of its coefficient's average (Kovach
        % 2017, eq. 20) by more than this many effective samples is left out
        % of the HOS estimate and of the window's partial delay filter. The
        % change dEDF lies in [-1, Inf), so the threshold ranges over [-1,
        % Inf]: 0 leaves out every entry whose removal raises the EDF at all,
        % -1 nearly every entry. Inf (default) or false disables the rule.
        edf_outlier_threshold = Inf;

        % A window in which more than this fraction of the coefficients is
        % flagged by the EDF rule is left out whole: UPDATE_BISPECTRUM gives
        % it zero weight, and GET_BLOCK drops it before the alignment.
        edf_outlier_window_fraction = 0.25;

        % Trimming criterion of the EDF rule (see EDF_OUTLIER_MASK): at each
        % coefficient the largest products are left out, in order of
        % magnitude, until the EDF of the rest is at least this fraction of
        % the number of windows (non-zero products). It runs before the dEDF
        % test (edf_outlier_threshold), which then acts on what is left.
        % Noise alone gives EDF/N of about 0.48 at order 3 (0.38 at order
        % 4), so a value well below that leaves noise untouched, and a
        % waveform that alone dominates a coefficient is kept when it is
        % present in at least about this share of the windows. Unlike the
        % dEDF test, it is not defeated by several outliers of similar size
        % at the same coefficient. 0 (default) or false disables it.
        edf_outlier_min_fraction = 0;

        % Remove the products of lower-order cumulants from the moment
        % estimate of the polyspectrum (see CUMULANT_CORRECTION_TERM): the
        % orders of the lower-order cumulants to remove, [] (default) for
        % none. 2 removes the second-order terms, the leakage of the
        % spectrum into the estimate where the frequencies of a subset of
        % the factors sum to (nearly) zero, with zero-mean coefficients
        % assumed; 1:order-1 leaves the sample cumulant. Block estimates
        % only (UPDATE_BISPECTRUM with initialize, HOS_REGRESS). With the
        % 'awplv' normalization, D and the bias term are formed from the
        % corrected products of the windows, so the corrected polycoherence
        % stays within the unit circle.
        cumulant_correction = [];

        use_gpu = false; %Use GPU when available

        chanweight =1; %Channel weighting in filter.
        wavesem = []; %Standard error of the waveform

     end

    properties (GetAccess = public, SetAccess=protected)

        % Current input buffer
        inputbuffer = [];

         % Current outputbuffer
        outputbuffer = [];
        reconbuffer = [];
        residualbuffer = [];
        shiftbuffer = [];

        % The inputs of the last frequency indexing (compute_freqindx), a
        % small struct that IS saved, so a rebuild of the Transient freqindx
        % after a load reproduces the indexing the HOS was estimated with even
        % if a setting or the mask changed afterwards
        freqindx_inputs = [];
        bufferPos = 0;
        sumlr=0;
        sumlr2=0;

        % Vector of sample frequencies in radian units
        radw = [];

        % Vector of sample indices
        sampt = [];

        % Vector of feature delays in the most recent input windows
        delay = 0;

        % Report of the last EDF outlier flagging (see EDF_OUTLIER_MASK):
        % iterations, entries flagged, EDF per coefficient before and after,
        % the fraction of coefficients flagged per window. Empty when the
        % rule is off.
        edf_outlier_info = [];
        sign =1;
        waveftlag = [];
        win = sasaki(1024);
      G = [];

    end

    properties (GetAccess = public, SetAccess = protected, Transient = true)

        % Structure containing information on frequency indexing (see
        % freq2index). It is a deterministic function of the order, buffer
        % size, sampling rate and band settings, and at 4th order its index
        % arrays run to hundreds of MB per object, so it is not saved with
        % the object (Transient) and is rebuilt on first access from the
        % settings (get.freqindx -> compute_freqindx), where objects with
        % identical settings share one copy through hosobject.freqindx_cache.
        freqindx = [];

    end

    properties (Hidden, SetAccess = protected)
        % 2 for an object made by this version of the class, where Inf
        % disables the EDF outlier rule; 1 (the default an object saved
        % before it receives on load) for svn r2163-r2175, where 0 did
        % (LOADOBJ maps that 0 to Inf).
        edf_outlier_rule = 1;
    end

    properties (Access = protected)
      bufferN = 1024;


%      wintype = 'hann'; % Default window type
      wintype = 'sasaki'; % Default window type

      BCpart = 0;
       highpassval = 0;
       lowpassval = .5; %%% Lowpass on the edges (max freq)
       glowpassval = .5; %%% Global lowpass
       slowpassval = .5; %%% freq. pair lowpass
       shighpassval = 0; %%% freq. pair highpass
       xlowpassval = .5; %%% OR lowpass
       xhighpassval = 0; %%% OR lowpass
      BIASnum = 0;

       Bval = 0;
       Bpartval = {};
       Dval = 1;
       padN = 0;
       regval=[];

        %%% If false, uses the older method which computed HOS  before
        %%% filer estimation, which is unnecessary in iterated estimation.
        %%% If true, then the partial_delay_filters are estimated for each
        %%% segment and the detection filter is obtained by shifting and
        %%% averaging the segment filters. This option is included for the
        %%% sake of debugging and will be removed eventually.
         use_partial_delay_method = true;

       do_indexing_update = true;
    end
    properties (Dependent = true)

%         inputfft
%         inputfiltered
%         input_shifted
        % Size of the input window
        buffersize

        % The feature waveform
        waveform;
        %FFT of the feature waveform
        wavefft;

       
        % The ifftshifted filter function
        filterfun %

        % FFT of the filterfunction
        filterfft %

        filterftlag;

        % Window applied to sample intervals
        window

        %Bicoherence (or polycoherence) in square form
        bicoh

        %Bicoherece (or polycoherence) in reduced form, as vector of non-redundant coefficients
        bicohreduced
        partialbicoh
        %Partial polycoherence of the feature in reduced form (see partialbicoh)
        partialbicohreduced
        H
        EDF
        highpass  ;

        % Lowpass on the edges (max freq); exclude regions in which the frequency axes exceeds this value
        lowpass ; %

        % Global lowpass: Exclude regions for which any frequency exceeds this value.
        glowpass ; %%

        % Highpass applied to sums of frequency pairs for order > 3.
        shighpass ; %%

        % Lowpass applied to sums of frequency pairs for order > 3.
        slowpass ; %%

       % "OR" lowpass and highpass: include regions in which ANY of the frequencies meet the criterion
       xlowpass ;

       % "OR" highpass.This is useful to design filters selective for the interior or exterior regions of the bispectrum.
       xhighpass ;
       %Bispectrum (unnormalized) in square form
        Bfull
        BIAS
        fullmap
        feature

        % Bispectrum (unnormalized) in reduced form, as vector of non-redundant coefficients.
        B
        Bpart ;
        D ;
        pad; %
        regressor;
        nchannels;
    end

    methods


        %%%% The following methods are defined within this file.
        function me = hosobject(order,varargin)
            % Hosobject contructor
            %
            %
            me.edf_outlier_rule = 2;
            if nargin ==0
                return
            end
            if isa(order,mfilename) || isa(order,'hosminimal') || isa(order,'struct')
               obj = order;
%                fns = [{'BIASnum'};setdiff(properties(obj),{'BIAS','Bfull','H','bicoh','current_threshold','sampling_rate','freqindx','buffersize','filterftlag','fullmap','partialbicoh','filterfft','filterfun','bicohreduced'})];
              fns = setdiff(fieldnames(obj),{'freqs','BIAS','Bfull','H','bicoh','current_threshold','freqindx','filterftlag','fullmap','partialbicoh','bicohreduced','partialbicohreduced'});

               metac = metaclass(me);
               props = metac.PropertyList;
               if iscell(props)
                 getprops = cellfun(@(x)strcmp(x.SetAccess,'public'),props);
                 propnames = cellfun(@(x)x.Name,props(getprops),'uniformoutput',false);
                 fns = [{'BIASnum'};intersect(fns,propnames)]; %This ensures that only fields with public set access are set to avoid unexpected behavior.
               else

                 getprops = strcmp({props.SetAccess},'public');
                 fns = [{'BIASnum'};intersect(fns,{props(getprops).Name})]; %This ensures that only fields with public set access are set to avoid unexpected behavior.
               end

               if isa(order,'struct')
                   % Fill in only the fields the struct LACKS, from a blank
                   % object. (Testing against fns, which by now holds only the
                   % public-set properties, overwrote a struct's own bufferN,
                   % freqs and freqindx with the blank object's defaults --
                   % bufferN = 1024 -- whatever the struct held.) A struct of
                   % the public properties carries buffersize, not bufferN.
                   fnsunset = setdiff({'fftN','bufferN','sampling_rate','lowpass','freqs','freqindx'},fieldnames(obj));
                   for k = 1:length(fnsunset)
                       for kk = 1:length(obj)
                           if strcmp(fnsunset{k},'bufferN') && isfield(obj,'buffersize') && ~isempty(obj(kk).buffersize)
                               obj(kk).bufferN = obj(kk).buffersize;
                           else
                               obj(kk).(fnsunset{k})=gather(me(1).(fnsunset{k}));
                           end
                       end
                   end
               end
               if length(obj)==1
                   obj(2:length(me)) = obj;
               elseif length(obj)>length(me)
                   me(length(obj)) = hosobject;
               end


               me(1).order = obj(1).order;
               if obj(1).check_sign
                    me(1).check_sign = mod(obj(1).order,2)~=0;
               end

               % Frequency indexing of the copy (backward compatibility).
               % A source whose indexing fits its HOS -- any initialized or
               % fitted hosobject, whatever version saved it -- passes that
               % indexing on unchanged and nothing below differs for it: its
               % B / D / Bpart / BIASnum are vectors over exactly that
               % ordering. A saved indexing is never recomputed. Its fields
               % have not changed since 2018, but freq2index revisions (2022,
               % 2023, 2024) changed which square-form cells remap reaches at
               % some sampling rates, so only the saved indexing is certain to
               % be the one the stored HOS and filter were made with.
               % A source WITHOUT a usable indexing -- a hosminimal (it stores
               % no HOS), a struct without freqindx, an object whose freqindx
               % was not saved, or a copy of a hosminimal made by earlier
               % versions (scalar B on an indexing built with the defaults) --
               % is indexed here from its OWN band and indexing settings.
               % (initialize alone indexes with its defaults -- highpass 2/N,
               % glowpass = lowpass, no diagonal slice, no mask -- and the
               % settings copied below do not re-index, do_indexing_update
               % being false.) Its HOS arrays are copied only if they fit that
               % indexing: a hosminimal's placeholders (B = 0, D = 1,
               % BIASnum = 0, Bpart = {}) are left out, so the copy keeps the
               % correctly sized arrays initialize makes and can be refit; the
               % source's integration matrices, a cache of its indexing, are
               % left out too and rebuilt by integration_matrices when needed.
               srchas = @(f) (isstruct(obj) && isfield(obj,f)) || (~isstruct(obj) && isprop(obj(1),f));
               srcfx = obj(1).freqindx;
               nBsrc = NaN;   % reduced coefficients in the source's B (NaN: it has no B)
               if srchas('B')
                   nBsrc = size(obj(1).B,1);
               end
               reindex = ~isstruct(srcfx) || ~isfield(srcfx,'Is') || ...
                   (~isnan(nBsrc) && nBsrc ~= size(srcfx.Is,1)+1);
               idxargs = {};
               if reindex
                   if isstruct(srcfx) && isfield(srcfx,'Is')
                       warning('hosobject:copy:reindex', ['The source''s frequency indexing does not fit its HOS (%d vs %d coefficients); ', ...
                           'the copy is indexed from the source''s band settings.'], size(srcfx.Is,1)+1, nBsrc)
                   elseif ~isempty(srcfx)
                       warning('hosobject:copy:reindex', ['The source''s frequency indexing is not a freq2index struct; ', ...
                           'the copy is indexed from the source''s band settings.'])
                   end
                   srcfx = [];
                   % the settings of an initialized source (keepfreqs set);
                   % a never-initialized one keeps initialize's defaults
                   if srchas('keepfreqs') && ~isempty(obj(1).keepfreqs)
                       ip = {'pad','glowpass','highpass','xlowpass','xhighpass','slowpass','shighpass','pdonly','diagonal_slice','include_signatures','mask'};
                       for k = 1:length(ip)
                           if srchas(ip{k})
                               idxargs(end+1:end+2) = {ip{k},gather(obj(1).(ip{k}))};
                           end
                       end
                   end
                   fns(ismember(fns,{'Imats','Iconjmats'})) = [];
               end
               % me(2:end), if any, are replaced by copies of obj(2:end) below,
               % so only me(1) is initialized here.
               me(1).initialize(obj(1).bufferN,obj(1).sampling_rate,obj(1).lowpass,obj(1).freqs,srcfx,idxargs{:},varargin{:})
               if reindex && nBsrc ~= size(me(1).freqindx.Is,1)+1
                   if nBsrc > 1
                       warning('hosobject:copy:hosDropped', ['The source''s HOS (%d coefficients) does not fit the indexing of its settings (%d); ', ...
                           'the copy is left without HOS (refit it with get_block).'], nBsrc, size(me(1).freqindx.Is,1)+1)
                   end
                   fns(ismember(fns,{'B','D','BIASnum','Bpart'})) = [];
               end

               me(1).do_indexing_update = false;
               priority = intersect({'order','buffersize','pad','lag','sampling_rate','keepfreqs'},fns);% These fields should be set first
               for k = 1:length(priority)
                   me(1).(priority{k}) = me(1).cleangpu(obj(1).(priority{k}));
               end
               fns = setdiff(fns,priority);
               for k = 1:length(fns)
                   if isprop(me(1),fns{k})
                        try
                       me(1).(fns{k}) = me(1).cleangpu(obj(1).(fns{k}));
%                        if me(1).lag~=obj(1).lag
%                            keyboard
%                        end
                        catch
                        end
                   end
               end
               % A struct saved by svn r2163-r2175, where an EDF outlier
               % threshold of 0 meant "off", carries no edf_outlier_rule: its
               % 0 becomes Inf, today's off. (An object source was mapped on
               % load, LOADOBJ.)
               if isstruct(obj) && ~isfield(obj,'edf_outlier_rule') && isequal(me(1).edf_outlier_threshold,0)
                   me(1).edf_outlier_threshold = Inf;
               end
               me(1).do_indexing_update = true;
               if ~reindex && isobject(obj) && isprop(obj(1), 'freqindx_inputs') && ~isempty(obj(1).freqindx_inputs)
                   me(1).freqindx_inputs = obj(1).freqindx_inputs;   % the indexing passed to initialize came with these inputs
               end
               if length(me)>1
                   me(2:end) = hosobject(obj(2:end));
               end
               return
            elseif  me(1).check_sign
               me(1).check_sign = mod(order,2)~=0;
            end

            if nargin < 1
                return
            elseif nargin == 1
                me.order = order;
                return
            else
                me.order = order;
            end

            me.initialize(varargin{:});
        end


        function reset(me)

            me(1).radw = ifftshift((0:me(1).fftN - 1 )' - floor((me(1).fftN)/2))/(me(1).fftN)*2*pi;
            me(1).sampt = ifftshift((0:me(1).fftN - 1 ) - floor((me(1).fftN)/2)');
            me(1).window_number = 0;
            me(1).sumlr =0;
            me(1).sumlr2 = 0;
            z=zeros(me(1).bufferN,1);
            z2=zeros(me(1).fftN,1);
            me(1).inputbuffer = z;
            me(1).outputbuffer = z;
            me(1).shiftbuffer = z2;
            me(1).PSD = [z2;0];
%             me(1).G = ones(size(z));
            me(1).bufferPos = 0;
            me(1).B(:)=1;me(1).B=double(me(1).B);
            me(1).G(:)=1;me(1).G=double(me(1).G);
            me(1).D(:)=1; me(1).D=double(me(1).D);
            me(1).BIASnum(:)=1; me(1).BIASnum = double(me(1).BIASnum);
            me(1).window_number=0;
            me(1).lag=1;
            me(1).Imats = {};
            me(1).Iconjmats = {};
            me(1).waveftlag=z;
            me(1).running_var = 1;
            me(1).running_ssq = 1;
            me(1).running_mean = 0;
            me(1).win = window(me(1).window,me(1).bufferN); %#ok<CPROP>
%             if me(1).fftN< me(1).bufferN || (~isempty(me(1).keepfreqs) && length(me(1).keepfreqs{1})~=me(1).bufferN)
%                 me(1).buffersize = me(1).bufferN;
% %                 me(1).fftN = me(1).bufferN;
%             end
            for k = 1:length(me(1).Bpart)
                me(1).Bpart{k}(:) = 0; me(1).Bpart{k} = double( me(1).Bpart{k});
            end

            me(1).waveform = z2;

            if isempty(me(1).threshold_order)
                me(1).threshold_order = me(1).order;
            end
            me(1).CDFbuffer=repmat(z2(:,ones(1,me(1).threshold_order)),me(1).CDFupsample,1);

            if length(me)>1
                me(2:end).reset();
            end

            %Set these to default values
            h = hosobject([]);
            fld =  {'do_bsp_update','do_bsp_update','do_filter_update','do_wave_update','do_update'};
            for k = 1:length(fld)
                me(1).(fld{k})=h.(fld{k});
            end
        end


        function out = get.freqindx(me)
            % Not saved (Transient): an object loaded from disk, or copied
            % from a struct without it, gets its indexing back here, from the
            % shared cache or by recomputation, without touching B, D or any
            % other fitted state. Only an initialized object (freqs set) with
            % indexing updates enabled rebuilds; otherwise [] is returned as
            % before, so initialize() still computes it with the settings it
            % is given.
            out = me.freqindx;
            if isempty(out) && me.do_indexing_update && ~isempty(me.freqs)
                out = me.rebuild_freqindx();
                me.freqindx = out;
            end
        end
        function out = get.Bfull(me)
          out = me.B(me.freqindx.remap);
          out(me.freqindx.PDconj) = conj(out(me.freqindx.PDconj));
        end
        function BCrm = get.bicoh(me)
           %%% Bicoherence in square form: the reduced form gathered through
           %%% freqindx.remap, one channel at a time (a channel's array is
           %%% indexed directly rather than through an offset copy of remap),
           %%% conjugated where PDconj is set. Channels stack along dimension
           %%% order (the dimension after the square form's).
          BC = me.bicohreduced;
          remap = me.freqindx.remap;
          pdc = me.freqindx.PDconj;
          nch = size(BC,3);
          q = repmat({':'},1,me.order);
          for k = 1:nch
              bc = BC(:,1,k);
              bcrm = bc(remap);
              bcrm(pdc) = conj(bcrm(pdc));
              if nch == 1
                  BCrm = bcrm;                 % no second full-size copy
              else
                  if k == 1
                      BCrm = zeros([size(remap) nch],'like',bcrm);
                  end
                  q{end} = k;
                  BCrm(q{:}) = bcrm;
              end
          end

        end
        function BC = get.bicohreduced(me)
            %%% Bicoherence (or polycoherence) in reduced form (non-redundat coefficients as a
            %%% vector)
          BC = me.B./me.D;
           bias = sqrt(me.BIASnum./(me.D.^2+eps));
          BC = (abs(BC)-bias).*BC./(abs(BC)+eps);

        end
         function pBC = get.partialbicohreduced(me)
           %Component of bicoherence attributed to the feature, in reduced
           %form (non-redundant coefficients as a vector, trailing slot NaN)
          FF = me.wavefft(me.freqindx.Is);
          FF(:,me.order) = conj(FF(:,me.order));
          FF = prod(FF,2);
          FF(end+1) =0;
          pBC = FF./me.D;
         end
         function pBC = get.partialbicoh(me)
           %Component of bicoherence attributed to the feature
          pBC = me.partialbicohreduced;
          pBC = pBC(me.freqindx.remap);
          pBC(me.freqindx.PDconj) = conj(pBC(me.freqindx.PDconj));

         end
        function pbcorr = pbcorr(me)
           %Correlation of feature partial polycohherence and sample polycoherence
          FF = me.wavefft(me.freqindx.Is);
          FF(:,me.order) = conj(FF(:,me.order));
          FF = prod(FF,2);
          FF(end+1) =0;
          pBC = FF./me.D;
          bc = me.bicohreduced;
          pbcorr = real((pBC'*bc)./sqrt(sum(abs(pBC).^2.).*sum(abs(bc).^2)));
        end
        function out = get.BIAS(me)
          bias = sqrt(me.BIASnum./(me.D.^2+eps));
          out = bias(me.freqindx.remap);
        end
        function set.BIAS(me,in)
             in(isnan(in))=0;
             if min(size(in))==1
                me.BIASnum = in.*me.D.^2;
            else
                me.BIASnum = [in(me.freqindx.reduce);0].*me.D.^2;
             end
        end
        function out = get.fullmap(me)
           out = me.freqindx.remap;
        end
        function set.lowpass(me,a)
           me.lowpassval = a./me.sampling_rate;
            me.update_frequency_indexing;
        end
        function set.shighpass(me,a)
           me.shighpassval = a./me.sampling_rate;
            me.update_frequency_indexing;
        end
        function set.slowpass(me,a)
           me.slowpassval = a./me.sampling_rate;
            me.update_frequency_indexing;
        end
        function set.glowpass(me,a)
           me.glowpassval = a./me.sampling_rate;
            me.update_frequency_indexing;
        end
        function set.xlowpass(me,a)
           me.xlowpassval = a./me.sampling_rate;
            me.update_frequency_indexing;
        end
        function set.highpass(me,a)
           me.highpassval = a./me.sampling_rate;
            me.update_frequency_indexing;
        end
        function set.xhighpass(me,a)
           me.xhighpassval = a./me.sampling_rate;
            me.update_frequency_indexing;
        end
        function out = get.lowpass(me)
          out = me.lowpassval*me.sampling_rate ;
        end
        function out = get.xlowpass(me)
           out = me.xlowpassval*me.sampling_rate;
        end
        function out = get.glowpass(me)
           out = me.glowpassval*me.sampling_rate;
        end
         function out = get.shighpass(me)
           out = me.shighpassval*me.sampling_rate;
         end
         function out = get.slowpass(me)
           out = me.slowpassval*me.sampling_rate;
        end
        function out = get.highpass(me)
          out =  me.highpassval*me.sampling_rate;
        end
        function out = get.xhighpass(me)
           out = me.xhighpassval*me.sampling_rate;
        end
        function out = get.buffersize(me)
            out = me.bufferN;
        end
        function set.buffersize(me,N)

           Norig = me.bufferN;
           me.bufferN = N;
           if islogical(me.padN)&& me.padN
               me.fftN = me.bufferN + N;
           elseif me.padN<1 && me.padN>0
               me.fftN = me.bufferN + round(me.padN*N);
           else
               me.fftN = me.padN + me.bufferN;
           end
           me.win = window(me.wintype,N);
           me.radw = ifftshift((0:me.fftN - 1 )' - floor((me.fftN)/2))/(me.fftN)*2*pi;
           me.sampt = ifftshift((0:me.fftN - 1 ) - floor((me.fftN)/2)');
           if me.do_indexing_update && (N ~= Norig || length(me.freqs{1})~=me.fftN)
                freqs = {me.fftfreq(me.fftN)*me.sampling_rate};
                freqs(1:me.order) = freqs;
                me.freqs = freqs;
                me.update_frequency_indexing;
           end
           me.reset;
        end
        function out = get.window(me)
           out =  me.wintype;
        end
        function set.window(me,win)
           me.wintype=win;
            me.win = window(win,me.bufferN); %#ok<*CPROPLC>
        end
        function out = get.filterftlag(me)
           %%% Filter FT without circular shift adjustment
            out = zeros(me.fftN,size(me.G,2),size(me.G,3),'like',me.G);
            out(me.keepfreqs{1},:,:) = me.G;
        end
        function out = get.filterfft(me)

            %%% Filter with lag adjustment
            out =me.filterftlag;

            %Adjust centering.
           dt = atan2(imag(me.lag),real(me.lag))/(2*pi)*me.fftN;
           delt = me.radw*dt;
           if isempty(me.radw)
               delt = 0;
           end
           out= exp(-1i*delt).*out;

        end
        function set.filterfft(me,in)

           in(isnan(in))=0;
           dt = atan2(imag(me.lag),real(me.lag))/(2*pi)*me.fftN;
           delt = me.radw*dt;
           F= exp(1i*delt).*in;

           me.G = F(me.keepfreqs{1},:,:) ;

        end
        function out = get.filterfun(me)
           %%% Filter function with lag adjustment
            F = me.filterfft;
%             out = ifftshift(real(ifft(F)));
            out = real(ifft(F));

        end
        function out = get.nchannels(me)
            out = size(me.filterfft,3);
        end
        function set.nchannels(me,in)
            for k = size(me.filterfft,3)+1:in
                 me.G(:,:,k) = me.G(:,:,end);
                 me.waveftlag(:,:,k) = me.waveftlag(:,:,end);
                 me.chanweight(k,1) = me.chanweight(end);
                 me.Bval(:,:,k) = me.Bval(:,:,end);
                 me.Dval(:,:,k) = me.Dval(:,:,end);
                 me.PSD(:,:,k) = me.PSD(:,:,end);
                 for kk = 1:length(me.Bpart)
                     me.Bpart{kk}(:,:,k) = me.Bpart{kk}(:,:,end);
                 end
                 me.BIASnum(:,:,k) = me.BIASnum(:,:,end);
            end
            if in < me.nchannels
                me.G = me.G(:,:,1:in);
                me.waveftlag = me.waveftlag(:,:,1:in);
                me.chanweight = me.chanweight(1:in);
                me.Bval= me.Bval(:,:,1:in);
                me.Dval = me.Dval(:,:,1:in);
                me.PSD = me.PSD(:,:,1:in);
                for kk = 1:length(me.Bpart)
                     me.Bpart{kk} = me.Bpart{kk}(:,:,1:in);
                end
                me.BIASnum = me.BIASnum(:,:,1:in);
            end
        end
        function out = get.wavefft(me)

            F = me.waveftlag;
        %    [~,mxi] = max(ifft(F.*me.filterftlag));

               %Adjust centering.
            dt = atan2(imag(me.lag),real(me.lag))/(2*pi)*me.fftN;% + me.sampt(mxi);
            delt = me.radw*dt;
            out = exp(1i*delt).*F;

%             out = real(ifft(F));

        end
         function set.wavefft(me,in)

             F = in;

            F(isnan(F))=0;
            %Adjust centering.
            dt = atan2(imag(me.lag),real(me.lag))/(2*pi)*me.fftN;
            delt = me.radw*dt;
            if isempty(delt)
                delt = 0;
            end
            if ~isempty(F)
                me.waveftlag = exp(-1i*delt).*F;
            end
        end
        function out = get.waveform(me)

            out = real(ifft(me.wavefft));

        end
        function set.waveform(me,in)

            if ~isempty(in)
               in(isnan(in))=0;
               F = fft(in);
               me.wavefft = F;
            end
        end

        function set.filterfun(me,in)

            if length(in)>me.bufferN
                warning('Filter function size does not match current buffer. Filter will be truncated.')
               in(me.bufferN+1:end)=[];
            elseif length(in)<me.bufferN
                warning('Filter function size does not match current buffer. Filter will be padded.')
                in(end+1:me.bufferN) = 0;
            end
            in(isnan(in))=0;
            in(end+1:me.fftN) = 0;
%             F =fft(fftshift(in));
            F =fft((in));
            me.filterfft = F;

        end

%         %%%%%%%
%         function out = get.current_learning_rate(me)
%             out = me.learningfunction;
%         end
        %%%%%%%%
        function out = get.EDF(me)

            % Cumulative effective degrees of freedom based on learning rate
            out = me.sumlr./me.sumlr2;
        end
        %%%%%%%
        function set.EDF(me,in)

            % When setting the EDF, take it to be a simple sample size
            me.sumlr = 1;
            me.sumlr2 = 1./in;
            me.window_number = in;
        end
        %%%%%%%
        function out = get.feature(me)
%             out = ifftshift(me.waveform);
             out = me.waveform;
        end
         %%%%%%%
        function set.feature(me,in)
%            me.waveform = fftshift(in);
           me.waveform = in;
        end
        %%%%%%%%


        function out = get.B(me)
           out = me.Bval;
        end
        function out = get.D(me)
           out = me.Dval;
        end
        function out = get.Bpart(me)
           out = me.Bpartval;
        end
        function set.B(me,in)
%             in(isnan(in))=0;
            if min(size(in))==1
                me.Bval = in;
            else
                me.Bval = [in(me.freqindx.reduce);nan];
            end
        end
        function set.D(me,in)
            in(isnan(in))=0;
            if min(size(in))==1
              	me.Dval=in;
            else
                me.Dval  = [in(me.freqindx.reduce);0];
            end
        end
        function  set.Bpart(me,in)
            if isnumeric(in)
                me.Bpartval={};

            elseif isempty(in) || min(size(in{1}))<=1
               	me.Bpartval=in;
            else
                for kk = 1:length(in)
                    me.Bpartval{kk} = [in{kk}(me.freqindx.reduce);0];
                end
            end
        end
        %%%%%%%
        function out = get.H(me)
           %%% Filter weights in square form: conj of the normalized,
           %%% bias-corrected polycoherence divided by the normalization,
           %%% gathered through freqindx.remap one channel at a time.
%             B = me.B(me.freqindx.remap); %#ok<*PROP>
%             B(me.freqindx.PDconj) = conj(B(me.freqindx.PDconj));
%             out = conj(B)./me.D(me.freqindx.remap).^2;
           BC = me.B./(me.D+eps);
           bias = sqrt(me.BIASnum./(me.D.^2+eps));
           bias(isnan(bias))=0;
           r = abs(BC)-bias;
           if me.zero_below_bias
               r(r<0) = 0;
           end
           BC = r.*BC./(abs(BC)+eps);
           h = BC./(me.D+eps);
          q = repmat({':'},1,me.order);
          remap = me.freqindx.remap;
          pdc = me.freqindx.PDconj;
          nch = size(h,3);

           for k = 1:nch
               hk = h(:,1,k);
               hh = hk(remap);
               hh(pdc) = conj(hh(pdc));
               if nch == 1
                   out = conj(hh);              % no second full-size copy
               else
                   if k == 1
                       out = zeros([size(remap) nch],'like',hh);
                   end
                   q{end} = k;
                   out(q{:}) = conj(hh);
               end
           end
        end

        %%%%%%%
        function set.edf_outlier_threshold(me,v)
            % A number in [-1, Inf]; Inf or false disables the rule.
            if islogical(v) && isscalar(v) && ~v
                v = Inf;
            end
            if ~(isnumeric(v) && isscalar(v) && isreal(v) && ~isnan(v) && v >= -1)
                error('hosobject:edf_outlier_threshold:badValue', ...
                    'edf_outlier_threshold must be a number in [-1, Inf] (Inf or false: off).')
            end
            me.edf_outlier_threshold = double(v);
        end

        function set.edf_outlier_min_fraction(me,v)
            % A number in [0, 1); 0 or false disables the trimming.
            if islogical(v) && isscalar(v) && ~v
                v = 0;
            end
            if ~(isnumeric(v) && isscalar(v) && isreal(v) && ~isnan(v) && v >= 0 && v < 1)
                error('hosobject:edf_outlier_min_fraction:badValue', ...
                    'edf_outlier_min_fraction must be a number in [0, 1) (0 or false: off).')
            end
            me.edf_outlier_min_fraction = double(v);
        end

        function set.cumulant_correction(me,v)
            % Positive integers; [], 0 or false: none; true: 2.
            if islogical(v) && isscalar(v)
                v = 2*double(v);
            end
            if isempty(v) || isequal(v,0)
                me.cumulant_correction = [];
                return
            end
            if ~(isnumeric(v) && isreal(v) && all(isfinite(v(:))) && all(v(:) >= 1) && all(v(:) == round(v(:))))
                error('hosobject:cumulant_correction:badValue', ...
                    'cumulant_correction must list positive integer orders ([] or false: none).')
            end
            me.cumulant_correction = unique(double(v(:)'));
        end

        function set.regressor(me,xin)
            setreg(me,xin);
        end
        function out = get.regressor(me)
            out = me.regval;
        end

        function factreg(me,Fin,varargin)

            R = fact2reg(Fin,'ignore',Fin==0,varargin{:});

            me.regressor = R;
        end
        %%%%%%%


        %%%


        function write_buffer(me,snip)
            if length(snip)>me.bufferN
                me.get_input(snip);
                return
            end
            if me.bufferPos==me.bufferN
                me.get_input(me.inputbuffer);
                me.bufferPos = 0;
                return
            end
           % getsnip = min(me.bufferN-me.bufferPos,length(snip));
            me.inputbuffer(length(snip)+(1:end-length(snip)),:) = me.inputbuffer(1:me.bufferN-length(snip),:);
            me.inputbuffer(1:length(snip),1:size(snip,2)) = me.cleangpu(snip);
            me.bufferPos = me.bufferPos + length(snip);
        end

        function out = update_criteria(me,Xfilt) %#ok<INUSL>
            out = ~any(isnan(Xfilt));
      %      out = true(1,size(Xfilt,2)); % Placeholder for now
        end

        function out = get.pad(me)
            out = me.padN;
        end
        function set.pad(me,in)
            me.padN = in;
            % if islogical(me.padN) && me.padN
            %     me.fftN = me.bufferN+me.padN;
            % else
                me.fftN = me.bufferN+me.padN;
            % end
        end

         %%%% These following lines declare methods that are defined in separate files within the
        %%%% @hosobject directory (see the files for explanations).
        update_frequency_indexing(me,freqindx,mask)
        %%%
        [lradj,lr] = learningfunction(me,learningrate,m,burnin)
        %%%
        [Xfilt,FXshift,sgn] = apply_filter(me,X,apply_window,return_shifted,varargin)
        %%%
        FFXpart = update_bispectrum(me,FXs,initialize)
        %%%
        [Gout,sgn] = partial_delay_filt(me,Xs,returnfull,use_sample_bispectrum,normalization)
        %%%
        power_iteration(me,X)
        %%%
        [msk,badwin,info] = edf_outlier_mask(me,A,wgt)
        %%%
        [c,wsum,used] = cumulant_correction_term(me,FXs,wgt,msk)
        %%%
        varargout = get_block(me,xin,maxiter,makeplot,segment,compno,initialize)
        %%%
        out = get_input(me,xin,apply_window,use_shifted,initialize)
        %%%
        update_filter(me)
        %%%
        [Xchop,T,segment] = chop_input(me,xin,apply_window,delay,segment)
        %%%
        varargout = hos_regress(me,yin,xin,do_permtest)
        %%%
        [Xthresh,trialthresh] = filter_threshold(me,Xfilt,thresh,use_adaptive_threshold)
        %%%
        [Xrec,Xfilt,Xthr,beta,Xmiss] = reconstruct(me,X,threshold,apply_window,use_adaptive_threshold,use_filtered_lmse,varargin)
        %%%
        do_updates(me,X,apply_window,use_shifted,initialize)
        %%%
        out =current_threshold(me,Xcent,thresh,offset)
        %%%
        out = xfilt(me,xin,apply_window)
        %%%
        [out,xfilts,xthrs,betas,xmiss] = xrec(me,xin,thresh,apply_window,varargin)
        %%
        out = xthresh(me,xin,return_sparse,apply_window)
        %%
        out = xprob(me,xin,return_sparse,apply_window)
        %%
        [out,snr,xrsm,noisesd,xfilt,xthr,g,xmiss] = xdetect(me,xin,pow,smwin,mask)
        %%
        out = ximp(me,xin,return_sparse,apply_window)
        %%
        initialize(me,N,sampling_rate,lowpass,freqs,freqindex,varargin)
        %%
        out = cleangpu(me,in)
        %%
        varargout = modgram(me,varargin)
    end

    methods (Static)
        function out = fftfreq(N)
            out = ifftshift((0:N-1)-floor(N/2))/N;
        end

        function me = loadobj(me)
            % An object saved by svn r2163-r2175 took an EDF outlier
            % threshold of 0 to mean "off"; today Inf does, and 0 is a
            % threshold. Such an object carries no edf_outlier_rule (it
            % loads as 1): its 0 becomes Inf.
            if ~isa(me,'hosobject')
                return
            end
            for k = 1:numel(me)
                if me(k).edf_outlier_rule < 2
                    if me(k).edf_outlier_threshold == 0
                        me(k).edf_outlier_threshold = Inf;
                    end
                    me(k).edf_outlier_rule = 2;
                end
            end
        end
    end


    methods (Static)
        function out = freqindx_cache(action, inputs, value)
            % Process-wide cache of freq2index results, keyed by their inputs
            % (compute_freqindx). 'get' returns the stored struct for INPUTS
            % or []; 'put' stores VALUE for INPUTS (the oldest entry is
            % dropped beyond maxEntries); 'clear' empties the cache (frees the
            % memory once no object references the arrays); 'count' returns
            % the number of entries.
            persistent entries
            if isempty(entries), entries = struct('inputs', {}, 'value', {}); end
            maxEntries = 4;
            out = [];
            switch lower(action)
                case 'get'
                    for k = numel(entries):-1:1
                        if isequal(entries(k).inputs, inputs)
                            out = entries(k).value;
                            return
                        end
                    end
                case 'put'
                    if numel(entries) >= maxEntries, entries(1) = []; end
                    entries(end+1) = struct('inputs', inputs, 'value', value);
                case 'clear'
                    entries = struct('inputs', {}, 'value', {});
                case 'count'
                    out = numel(entries);
                otherwise
                    error('hosobject:freqindx_cache', 'unknown action %s', action);
            end
        end
    end

end


