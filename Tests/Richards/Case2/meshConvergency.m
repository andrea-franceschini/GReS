close all;
% clear;
output_dir = 'Output';
input_dir = 'Input';
figures_dir = fullfile(output_dir,"Images");

%% ------------------------------ Set up the Domain -----------------------
% Set the simulation parameters for the non-linear solver.
simParam = SimulationParameters(fullfile(input_dir,'simparamMeshConv.xml'));

% Create an object of the Materials class and read the materials file
mat = Materials(fullfile(input_dir,'materials.xml'));

result = struct('pressure',[],'saturation',[],'height',[]);
meshList = [10 20 40 80 160];
for i=1:length(meshList)
    % Create the Mesh object
    grid = Grid();

    % Set the input file name
    fileName = fullfile(input_dir,'Mesh',strcat('Column',int2str(meshList(i)),'.msh'));

    % Import mesh data into the Mesh object
    grid.importMesh(fileName);
    grid.processGeometry();

    % Creating boundaries conditions.
    bound = Boundaries(grid,fullfile(input_dir,'boundaries.xml'));

    % ------------------ Set up and Calling the Solver -----------------------
    % Create and set the print utility
    printUtils = OutState(fullfile(input_dir,'outputMeshConv.xml'));

    % Create object handling construction of Jacobian and rhs of the model
    domain = Domain('Grid',grid,...
                         'Materials',mat,...
                         'Boundaries',bound);

    domain.addPhysicsSolver('VariablySaturatedFlow');

    % Set initial conditions directly modifying the state object
    p = getState(domain,"pressure");
    p(:) = -9.8066e4;
    setState(domain,p,"pressure");

    % Set and solve the simulation
    solver = NonLinearImplicit('simulationparameters',simParam,...
                           'model',Model(domain),...
                           'output',printUtils);
    solver.simulationLoop();

    % Saving the analysis information
    numb = 0.;
    tol = 0.01;
    nodesP = find(abs(grid.cells.center(:,1)-numb) < tol & abs(grid.cells.center(:,2)-numb) < tol);

    result(i).height = grid.cells.center(nodesP,3);
    sample = solver.getResults(1,"Domain_1");
    result(i).pressure = sample.pressure(nodesP);
    result(i).saturation = sample.saturation(nodesP);

    clearvars -except input_dir figures_dir model simParam mat result meshList i
end

%% --------------------- Post Processing the Results ----------------------
image_dir = fullfile(pwd,figures_dir);
if ~isfolder(image_dir)
    mkdir(image_dir)
end

% Ajusting the legend
tstr = strcat(int2str(meshList(:)),' Cells');

% Ajusting the pressure
weight = mat.getFluid().getSpecificWeight();

%Plotting pressure head
figure('Position', [100, 100, 700, 700])
hold on
for i=1:length(result)
    plot(result(i).pressure/weight,result(i).height,'.-', 'LineWidth', 2, 'MarkerSize', 14);
end
xlabel('Pressure (m)')
ylabel('Height (m)')
legend(tstr, 'Location', 'northwest')
set(gca,'FontName', 'Liberation Serif', 'FontSize', 16, 'XGrid', 'on', 'YGrid', 'on')
% export figure with quality
stmp = fullfile(image_dir,'mesh_pressure.png');
exportgraphics(gcf,stmp,'Resolution',400)

%Plotting saturation
figure('Position', [100, 100, 700, 700])
hold on
for i=1:length(result)
    plot(result(i).saturation,result(i).height,'.-', 'LineWidth', 2, 'MarkerSize', 14);
end
xlabel('Saturation')
ylabel('Height (m)')
legend(tstr, 'Location', 'northwest')
str = strcat('t = ',tstr);
set(gca,'FontName', 'Liberation Serif', 'FontSize', 16, 'XGrid', 'on', 'YGrid', 'on')
% export figure with quality
stmp = fullfile(image_dir,'mesh_saturation.png');
exportgraphics(gcf,stmp,'Resolution',400)
