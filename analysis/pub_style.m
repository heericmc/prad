function S = pub_style()
%PUB_STYLE  Shared publication style for the figure scripts in this folder.
% Figures are drawn on a large page (11 x 8.5 in landscape for single-panel plots) with
% large text, so they stay readable once scaled down to a journal column width.
%   tick labels       26 pt      axis labels / colorbar labels   28 pt
%   inside the axes   18 pt      (legends, annotations, point labels)
%   axes lines        1.5 pt
% At a 7 in printed width an 11 in page scales by 0.64: ticks ~16.5 pt, in-plot ~11.5 pt.
S.FONT    = 'Times New Roman';
S.FS_TICK = 26;
S.FS_LAB  = 28;
S.FS_IN   = 18;
S.LW_AX   = 1.5;
S.W       = 11;     % default page, inches
S.H       = 8.5;
end
