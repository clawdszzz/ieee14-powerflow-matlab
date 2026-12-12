function c = plot_colors()
%PLOT_COLORS  Shared neutral palette so all figures look consistent.
%
%   c.main    primary series (slate blue)
%   c.accent  comparison / highlight (orange)
%   c.ref     reference lines and limits (grey)
%   c.warn    values that violate a limit (dark red)
c.main   = [0.22 0.40 0.58];
c.accent = [0.85 0.45 0.10];
c.ref    = [0.45 0.45 0.45];
c.warn   = [0.70 0.15 0.15];
end
