function runTutorials()
%RUNTUTORIALS Execute all GReS tutorials and report failures.

root = gres_root();

tutorials = [
    "firstSteps/firstSteps.mlx"
    "firstSteps/runFirstSteps.m"
    "grid/grid.mlx"
    "terzaghiPoroelasticity/terzaghi.mlx"
    "richardsUnsaturatedFlow/richards.mlx"
    "stepBystepSimulation/stepByStep.mlx"
    "sedimentation/sedimentation.mlx"
    "utils/restart.m"
];

failed = false(size(tutorials));

for i = 1:numel(tutorials)
    fprintf('Running %s ...\n', tutorials(i));
    try
        runTutorial(fullfile(root, "Tutorial", tutorials(i)));
        fprintf('PASSED: %s\n', tutorials(i));
    catch ME
        failed(i) = true;
        fprintf(2, 'FAILED: %s\n', tutorials(i));
        fprintf(2, '%s\n', getReport(ME));
    end
end

fprintf('\nTutorials passed: %d/%d\n', nnz(~failed), numel(tutorials));

if any(failed)
    error('GReS:TutorialFailure', ...
        '%d tutorial(s) failed.', nnz(failed));
end

end

function runTutorial(filename)
% Execute each tutorial in an isolated function workspace.

originalFolder = pwd;
cleanup = onCleanup(@() cd(originalFolder));

[folder, ~, ~] = fileparts(filename);
cd(folder);

[~] = evalc('run(filename);');

end