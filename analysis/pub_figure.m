function fig = pub_figure(W, H)
%PUB_FIGURE  New figure drawn at its page size (inches; default 11 x 8.5 landscape), set up
% so print() writes exactly that page (see pub_save). Also sets Times New Roman as the
% default font for everything created in it.
S = pub_style();
if nargin < 1, W = S.W; end
if nargin < 2, H = S.H; end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 W H]);
if W >= H, orient = 'landscape'; else, orient = 'portrait'; end
set(fig, 'PaperUnits', 'inches', 'PaperOrientation', orient, 'PaperSize', [W H], ...
         'PaperPosition', [0 0 W H], 'Renderer', 'painters', 'RendererMode', 'manual');
set(fig, 'defaultAxesFontName', S.FONT, 'defaultTextFontName', S.FONT, ...
         'defaultLegendFontName', S.FONT, 'defaultColorbarFontName', S.FONT, ...
         'defaultAxesFontSize', S.FS_TICK, 'defaultAxesLabelFontSizeMultiplier', S.FS_LAB/S.FS_TICK, ...
         'defaultAxesTitleFontSizeMultiplier', S.FS_LAB/S.FS_TICK, 'defaultAxesLineWidth', S.LW_AX, ...
         'defaultTextFontSize', S.FS_IN, 'defaultLegendFontSize', S.FS_IN);
end
