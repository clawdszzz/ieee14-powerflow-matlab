function save_figure(fig, filename, height_px)
%SAVE_FIGURE  Export a figure as a 150 dpi PNG about 1600 px wide.
%
%   save_figure(fig, filename, height_px)
%
%   Inputs
%     fig        figure handle
%     filename   output .png path
%     height_px  image height in pixels (default 900)
%
%   Uses print(), which works in both MATLAB and GNU Octave.

if nargin < 3, height_px = 900; end
dpi = 150;
w_in = 1600 / dpi;
h_in = height_px / dpi;
set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 w_in h_in], ...
    'PaperSize', [w_in h_in], 'Units', 'inches', 'Position', [0.5 0.5 w_in h_in]);
print(fig, filename, '-dpng', sprintf('-r%d', dpi));
close(fig);
end
