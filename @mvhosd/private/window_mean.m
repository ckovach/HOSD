function m = window_mean(x,w)
% m = window_mean(x,w)
%
% Mean of x over windows (dimension 2), NaN left out. With w empty this is
% nanmean(x,2). Otherwise w (1 x windows x channels, 0 or 1) weights each
% channel's windows: the EDF outlier rule's mask, ~badwin, so that a window
% flagged on channel k leaves channel k's average only.
%
% See also MVHOSD/GET_BLOCK MVHOSD/ALIGN

    if isempty(w)
        m = nanmean(x,2); %#ok<NANMEAN>
        return
    end
    wx = w.*x;
    keep = ~isnan(wx);
    wx(~keep) = 0;
    m = sum(wx,2)./sum(w.*keep,2);
end
