function [matrix, col_idx_struct] = read_table_cached(table_file)
% Same as read_table, but keeps each file's contents in memory after the first read.
% The syphilis transition CSVs are read every simulated month (sy_transition, sy_shellMod);
% reading each once per MATLAB process saves about 12 s per iteration. An entry is re-read
% when the file's modification time or size changes.
    persistent cache
    if isempty(cache)
        cache = containers.Map('KeyType', 'char', 'ValueType', 'any');
    end
    key = char(table_file);
    info = dir(key);
    if isempty(info)
        [matrix, col_idx_struct] = read_table(key); % missing file: read_table reports the error
        return
    end
    stamp = [info.datenum, info.bytes];
    if isKey(cache, key)
        entry = cache(key);
        if isequal(entry.stamp, stamp)
            matrix = entry.matrix;
            col_idx_struct = entry.cols;
            return
        end
    end
    [matrix, col_idx_struct] = read_table(key);
    cache(key) = struct('stamp', stamp, 'matrix', matrix, 'cols', col_idx_struct);
end
