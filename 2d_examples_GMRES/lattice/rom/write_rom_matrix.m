function write_rom_matrix(filename,matrix)
% v7.3 supports angular snapshots larger than 2 GB. Store a named matrix.
[folder,stem,ext] = fileparts(char(filename));
assert(strcmp(ext,'.mat'),'Snapshot/basis output must be MAT.');
if ~isempty(folder) && ~isfolder(folder)
    mkdir(folder);
end
data = struct();
data.(matlab.lang.makeValidName(stem)) = matrix;
save(filename,'-struct','data','-v7.3');
end
