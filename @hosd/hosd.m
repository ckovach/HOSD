
classdef hosd < handle

% This class implements HOSD with a cumulant threshold for choosing the number of components. 

properties
    order
    maxcomps = 1;
    threshold = .05;
    multivariate = false;
    niter = 25;
    liveplot = true;
    lookahead = 0;
    hosf = [];
    blank = true;
    apply_ICA = false; %Use ICA at outset
    ICA_unmixing = [];
    % The mixing that belongs to ICA_unmixing: channels x components, column
    % j the pattern of activation j (column j of x*ICA_unmixing) on the
    % channels, with ICA_unmixing.'*ICA_mixing the identity. A multivariate
    % fit on the activations maps each component's feature to the channels
    % with it (the hos property), so the channel-space feature has the
    % activation's map as its pattern and ADDCOMP deflates the channels along
    % that map. Empty (default): pinv(ICA_unmixing), which is the mixing when
    % the unmixing holds every activation of a square decomposition; for a
    % subset of the activations it is the pattern of the unmixing weights
    % themselves, and the deflation then leaks into the projections on the
    % activations left out.
    ICA_mixing = [];
    hosica
    % Template hosobject for the NEXT component appended by run/addcomp.
    % Empty (default) means each new component copies hosica(1), so every
    % component shares the first one's parameters. Setting it -- normally
    % via addcomp(x,template) -- appends a component with DIFFERENT
    % parameters, e.g. a 4th-order component fit to the residual of a
    % 3rd-order one. This works because the hosobject array already
    % chains residually PER ELEMENT (see hosobject/xrec and /xdetect,
    % which recurse me(1) then me(2:end) on the residual) and the
    % hosobject copy constructor recurses element-wise, so heterogeneous
    % parameters survive round-tripping through the `hos` getter.
    % Consumed (reset to []) by the run that builds the component.
    component_template = [];
end

properties (Dependent = true)
    hos
end

methods

    function me = hosd(varargin)
        
        if nargin > 0
            if isa(varargin{1},'hosd')
                obj = varargin{1};
                me.hosica = hosobject(obj.hos);
                props = setdiff(fieldnames(obj),'hos');
                for k = 1:length(props)
                    me.(props{k}) = obj.(props{k});
                end

            else
                
                if isa(varargin{1},'mvhosd')
                   
                    me.hosica = mvhosd(varargin{1});
                    me.multivariate = true;
        
                elseif isa(varargin{1},'hosobject')
                    
                    me.hosica = hosobject(varargin{1});
                    me.multivariate = false;
                  elseif isa(varargin{1},'hosd')
                    me.hosica = hosobject(varargin{1});
        
                end
                
                props = fieldnames(me);
                rm = [];
                for k = 1:length(props)
                    idx = find(strcmpi(varargin,props{k}));
                    if ~isempty(idx)
                        rm = [rm,idx,idx+1];    
                        me.(props{k}) = varargin{idx+1};
                    end
                end
                varargin(rm) = [];
        
                if isempty(me.hosica)
                    if me.multivariate
                        me.hosica = mvhosd(varargin{:});
                    else
                        me.hosica = hosobject(varargin{:});
                    end
                end
                me.order = unique([me.hosica.order]);
            end
            if ~islogical(me.apply_ICA) && max(size(me.apply_ICA))>1
                me.ICA_unmixing = me.apply_ICA;
                me.apply_ICA = true;
            end
            me.check_ICA_mixing;
        end

    end

        
       
%%%%%%
    function out = get.hos(me)
        if ~isempty(me.apply_ICA) && me.apply_ICA && ~me.blank && isa(me.hosica,'mvhosd') 
            me.check_ICA_mixing;
            if isempty(me.ICA_mixing)
                featmap = pinv(me.ICA_unmixing);
            else
                featmap = me.ICA_mixing.';
            end
            for k = 1:length(me.hosica)
                out(k) = mvhosd(me.hosica(k));
                out(k).filterfun = permute(squeeze(out(k).filterfun)*me.ICA_unmixing',[1 3 2]);
                out(k).feature = permute(squeeze(out(k).feature)*featmap,[1 3 2]);
            end
        elseif isa(me.hosica,'mvhosd'   )         
            out = mvhosd(me.hosica);
        else
            out = hosobject(me.hosica);
        end
    
    end

    function check_ICA_mixing(me)
        % Refuse an ICA_mixing that does not belong to ICA_unmixing: the
        % channel-space deflation removes each component along the mixing
        % and the fit sees the residual through the unmixing, which is
        % consistent only when ICA_unmixing.'*ICA_mixing is the identity.
        if isempty(me.ICA_mixing)
            return
        end
        W = me.ICA_unmixing;
        A = me.ICA_mixing;
        if ~isnumeric(A) || ~ismatrix(A) || ~isequal(size(A),size(W))
            error('hosd:ICA_mixing:size', ['ICA_mixing must be channels x components, the size of ICA_unmixing ' ...
                '(the unmixing given as apply_ICA), %s; it is %s.'], mat2str(size(W)), mat2str(size(A)))
        end
        dev = max(max(abs(W.'*A - eye(size(W,2)))));
        if ~(dev <= 1e-6)
            error('hosd:ICA_mixing:notInverse', ['ICA_unmixing.''*ICA_mixing must be the identity, and departs from it ' ...
                'by up to %.3g: each column of ICA_mixing must be the map of the activation that the same column of ' ...
                'ICA_unmixing extracts.'], dev)
        end
    end

    %%%%% functions defined in separate files
    [XF,xthr,betas] = addcomp(me,x,varargin)        
    [XF,xthr,betas] = run(me,x,start_at_component,varargin)

end


end