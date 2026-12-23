function folder = anisotropic_results_dir()
% Return the data folder for this case, relative to the project checkout.
case_dir = fileparts(mfilename('fullpath'));
[family_dir, case_name] = fileparts(case_dir);
folder = fullfile(fileparts(family_dir),'2d_example_results','FCG',case_name);
end
