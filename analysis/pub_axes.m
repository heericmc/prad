function pub_axes(ax)
%PUB_AXES  Apply the shared publication style to existing axes (see pub_style): fonts,
% axis line width, light major grid only, box on. Call after plotting, before labels are
% final -- it also resizes any existing x/y labels, legend and colorbar.
S = pub_style();
for a = ax(:)'
    set(a, 'FontName', S.FONT, 'FontSize', S.FS_TICK, 'LabelFontSizeMultiplier', S.FS_LAB/S.FS_TICK, ...
           'LineWidth', S.LW_AX, 'GridAlpha', 0.2, 'XMinorGrid', 'off', 'YMinorGrid', 'off', 'Box', 'on');
    set([a.XLabel a.YLabel], 'FontName', S.FONT, 'FontSize', S.FS_LAB);
    if ~isempty(a.Legend), set(a.Legend, 'FontName', S.FONT, 'FontSize', S.FS_IN); end
    cb = a.Colorbar;
    if ~isempty(cb)
        set(cb, 'FontName', S.FONT, 'FontSize', S.FS_TICK, 'LineWidth', S.LW_AX);
        set(cb.Label, 'FontName', S.FONT, 'FontSize', S.FS_LAB);
    end
end
end
