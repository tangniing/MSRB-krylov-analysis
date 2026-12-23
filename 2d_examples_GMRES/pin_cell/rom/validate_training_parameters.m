function validate_training_parameters(expected,data_dir)
% Snapshots must retain the original s-outer/a-inner training column order.
global Nx Ny
if nargin<2, data_dir=fullfile(fileparts(fileparts(mfilename('fullpath'))),'data'); end
paths = {fullfile(data_dir,sprintf('training-parameters-%d-%d-train%d.txt',Nx,Ny,size(expected,1))), ...
    fullfile(data_dir,'training-parameters.txt')};
for k = 1:numel(paths)
    if isfile(paths{k})
        actual = readmatrix(paths{k});
        assert(isequal(size(actual),size(expected)) && ...
            norm(actual-expected,'fro')<1e-10*max(1,norm(expected,'fro')), ...
            'Training parameters/order do not match snapshot columns: %s.',paths{k});
        return;
    end
end
warning('pin_cell:ParameterOrder','No training-parameters TXT; assuming original training column order.');
end
