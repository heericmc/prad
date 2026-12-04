function text_xticklabels(ax)
%TEXT_XTICKLABELS  Redraw the x tick labels of each axes as text() objects.
% Workaround for a MATLAB R2026a rendering bug: at large page sizes, print -r300 rasterises
% axis tick labels with erratic offsets and clipping (e.g. "200" printed as "2("), while
% text() objects of the same size render correctly. The real tick labels are blanked but
% kept, so the layout still reserves their space. Call after pub_axes, once the x/y limits
% and ticks are final (it freezes them).
for a = ax(:)'
    xt = a.XTick;  yl = a.YLim;
    lbl = a.XTickLabel;
    a.XTickMode = 'manual';  a.YLimMode = 'manual';
    a.XTickLabel = repmat({' '}, numel(xt), 1);
    for j = 1:numel(xt)
        if xt(j) < a.XLim(1) || xt(j) > a.XLim(2), continue; end
        text(a, xt(j), yl(1) - 0.025*diff(yl), lbl{j}, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', 'FontName', a.FontName, 'FontSize', a.FontSize, ...
            'Color', a.XColor, 'Clipping', 'off');
    end
end
end
