function n = coefficient_count(me)
% n = me.coefficient_count()
%
% The number of coefficients of the HOS estimate for the object's current
% order, buffer size, sampling rate and band settings: size(freqindx.Is,1)
% as FREQ2INDEX lays the indexing out, computed from the principal domain
% alone (FREQ2INDEX with count_only), without the index arrays over the
% whole grid of frequencies. Those arrays dominate the time and memory of
% building an object at 4th order (hundreds of MB and about a second at a
% 10 s window and a 20 Hz lowpass), so an object made with a placeholder
% indexing, which has the settings but builds none,
%
%   h = hosobject(order,N,sampling_rate,lowpass,[],struct('Is',zeros(0,order)),...);
%   n = h.coefficient_count();
%
% gives the number of coefficients an object made with the same arguments
% estimates, at the cost of the principal domain alone.
%
% See also FREQ2INDEX, FIND_PRINCIPAL_DOMAIN, COMPUTE_FREQINDX
%
% Copyright Christopher K. Kovach, University of Nebraska Medical Center 2026

    [~, ~, in] = me(1).compute_freqindx(me(1).mask, false);
    n = freq2index(me(1), in.freqs, in.order, in.lowpass, in.highpass, in.keepfreqs, in.pdonly, [], ...
        in.mask, in.xlowpass, in.xhighpass, in.slowpass, in.shighpass, in.diagonal_slice, in.include_signatures, true);
end
