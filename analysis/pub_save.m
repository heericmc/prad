function pub_save(fig, name)
%PUB_SAVE  Write <name>.png (300 dpi) and <name>.pdf (vector) of the whole figure page into
% the output/ folder next to this file. print() is used rather than exportgraphics, whose
% tight crop can drop the right-hand axis line.
outDir = fullfile(fileparts(mfilename('fullpath')), 'output');
if ~isfolder(outDir), mkdir(outDir); end
outBase = fullfile(outDir, name);
print(fig, [outBase '.pdf'], '-dpdf', '-r300');
print(fig, [outBase '.png'], '-dpng', '-r300');
fprintf('saved %s.png (+ .pdf)\n', outBase);
end
