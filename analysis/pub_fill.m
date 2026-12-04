function pub_fill(ax, margin)
%PUB_FILL  Stretch a single axes to fill its figure page, leaving MARGIN inches (default
% 0.2) outside its tick/axis labels. MATLAB's default axes position leaves ~1 in empty on
% the right, which print() keeps (pub_save writes the whole page). Call after all labels,
% ticks and the colorbar are final.
if nargin < 2, margin = 0.2; end
fig = ancestorFigure(ax);
set([fig ax], 'Units', 'inches');
drawnow;
F  = fig.Position;  ti = ax.TightInset;            % [left bottom right top] label space
ax.Position = [ti(1) + margin, ti(2) + margin, ...
               F(3) - ti(1) - ti(3) - 2*margin, F(4) - ti(2) - ti(4) - 2*margin];
end

function f = ancestorFigure(h)
f = h;
while ~isa(f, 'matlab.ui.Figure'), f = f.Parent; end
end
