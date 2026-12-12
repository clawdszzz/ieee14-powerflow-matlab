function write_csv(filename, header, data)
%WRITE_CSV  Write a table of numbers and/or text to a CSV file.
%
%   write_csv(filename, header, data)
%
%   Purpose
%     Plain fprintf-based CSV writer that behaves the same in MATLAB and
%     GNU Octave (no table/writetable dependency).
%
%   Inputs
%     filename  output path
%     header    1 x nc cell array of column names
%     data      numeric matrix (nr x nc), or nr x nc cell array whose
%               entries are numbers or char vectors
%
%   Numbers are written with 10 significant digits.

fid = fopen(filename, 'w');
assert(fid > 0, 'write_csv: cannot open %s', filename);
fprintf(fid, '%s\n', strjoin(header, ','));
if isnumeric(data)
    data = num2cell(data);
end
for r = 1:size(data, 1)
    cells = cell(1, size(data, 2));
    for c = 1:size(data, 2)
        v = data{r, c};
        if ischar(v)
            cells{c} = v;
        elseif islogical(v)
            cells{c} = sprintf('%d', v);
        else
            cells{c} = sprintf('%.10g', v);
        end
    end
    fprintf(fid, '%s\n', strjoin(cells, ','));
end
fclose(fid);
end
