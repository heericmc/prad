function h = case_lines(ax, U_HX, labelled)
%CASE_LINES  Vertical markers at the target edge (r = U_HX, dashed) and corner
% (r = U_HX*sqrt(2), dotted) on a radial-profile axes. Returns the two line handles, whose
% DisplayNames can be passed to legend().
% With labelled = true, small rotated "Case Edge" / "Case Corner" labels are written along
% the bottom of each line instead (the bottom of a T(r) panel is clear of the data). They
% are plain text() objects rather than xline labels, which clip the x tick labels in the
% exported PNG. Call after the axes limits are final: the y limits are frozen here.
if nargin < 3, labelled = false; end
h(1) = xline(ax, U_HX,         'k--', 'LineWidth', 1.5, 'DisplayName', 'Case Edge');
h(2) = xline(ax, U_HX*sqrt(2), 'k:',  'LineWidth', 1.5, 'DisplayName', 'Case Corner');
if labelled
    S  = pub_style();
    yl = ylim(ax);  ylim(ax, yl);
    lbl = {'Case Edge', 'Case Corner'};
    for k = 1:2
        text(ax, h(k).Value, yl(1) + 0.02*diff(yl), lbl{k}, 'Rotation', 90, ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', ...
            'FontSize', round(0.8*S.FS_IN), 'FontName', S.FONT, 'Clipping', 'on');
    end
end
end
