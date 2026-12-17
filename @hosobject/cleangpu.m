function out = cleangpu(me,in)

% me.cleangpu           Gather everything the hosobject (each element of an
%                       array) holds on the GPU. The object, a handle, is
%                       changed in place and returned.
% out = me.cleangpu(in) The same for IN: a gpuArray, or a cell array, struct
%                       or hosobject that holds gpuArrays at any depth.
%                       Whatever holds none is returned as it is.
%
% A fit with use_gpu = true does its computations on the GPU, where the
% statistics it accumulates stay. GET_BLOCK calls CLEANGPU at the end of
% each component's fit, so that a fitted object holds ordinary arrays only:
% it can be applied to data on the CPU, copied, saved, and loaded on a
% computer without a GPU. GET_INPUT does so after a record on the CPU; with
% data that are on the GPU already the object stays there, for the next
% update, until CLEANGPU is called.
%
% See also GATHER, HOSOBJECT/GET_BLOCK, HOSOBJECT/GET_INPUT.

if nargin < 2
    in = me;
end

out = in;
if isa(in,'gpuArray')
    out = gather(in);
elseif iscell(in)
    for k = 1:numel(in)
        out{k} = me(1).cleangpu(in{k});
    end
elseif isstruct(in)
    fn = fieldnames(in);
    for kk = 1:numel(in)
        for k = 1:length(fn)
            out(kk).(fn{k}) = me(1).cleangpu(in(kk).(fn{k}));
        end
    end
elseif isa(in,'hosobject')
    % Stored properties only: a dependent one is computed from them, and
    % reading the transient one, freqindx, would rebuild it when it is empty
    % (it is never on the GPU).
    metac = metaclass(in);
    props = metac.PropertyList;
    props = props(~[props.Dependent] & ~[props.Constant] & ~[props.Transient]);
    fn = {props.Name};
    for kk = 1:numel(in)
        for k = 1:length(fn)
            val = in(kk).(fn{k});
            if isa(val,'gpuArray') || iscell(val) || isstruct(val)
                in(kk).(fn{k}) = me(1).cleangpu(val);
            end
        end
    end
end
end
