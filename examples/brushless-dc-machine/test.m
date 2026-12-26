% EMDLAB: Electrical Machines Design Laboratory
%
% Example: Calculation of the magnetic field generated
% by one phase of an 8/6 switched reluctance motor.
%
% The excited coil arms are automatically identified
% based on their geometrical positions.

%% Initialization

clc;
clear;
close all;

addpath(genpath('C:\emdlab-win64'));

%% Stator dimensions

gv_ISD  = 74;       % Inner stator diameter [mm]
gv_OSD  = 125;      % Outer stator diameter [mm]
gv_Lstk = 70;       % Stack length [mm]
gv_Ns   = 8;        % Number of stator poles
gv_wst  = 12;       % Stator tooth width [mm]
gv_dss  = 15;       % Stator slot depth [mm]
gv_bs0  = 8;        % Stator slot opening [mm]
gv_hs0  = 1;        % Slot opening height [mm]
gv_tta  = 15;       % Tooth tip angle [deg]

%% Rotor dimensions

gv_Nr  = 6;         % Number of rotor poles
gv_Dsh = 28;        % Shaft diameter [mm]
gv_gap = 0.5;       % Air gap thickness [mm]
gv_dsr = 10;        % Rotor slot depth [mm]
gv_wsr = 15;        % Rotor slot width [mm]

gv_ORD = gv_ISD-2*gv_gap;

%% Winding parameters

Nturns = 100;       % Number of turns per pole
Ia     = 5;         % Phase A current [A]

%% Define geometry database

g = emdlab_g2d_db;

%% Generate stator geometry

emdlab_g2d_lib_tc1( ...
    g,gv_ISD,gv_OSD,gv_Ns, ...
    gv_wst,gv_dss,gv_bs0,gv_hs0,gv_tta, ...
    'stator','sc','sap');

%% Generate rotor geometry

emdlab_g2d_lib_tc14( ...
    g,gv_Dsh,gv_ORD,gv_Nr, ...
    gv_dsr,gv_wsr, ...
    'rotor','rap');

%% Define radial mesh size function

r_mesh = [ ...
    gv_Dsh/2, ...
    gv_ORD/2-gv_dsr, ...
    gv_ORD/2, ...
    gv_ISD/2, ...
    gv_ISD/2+gv_dss, ...
    gv_OSD/2];

h_mesh = [3,2,0.3,0.3,2,3];

f_mesh = @(r) interp1( ...
    r_mesh,h_mesh,r,'linear','extrap');

g.setMeshLengthByRadialFunction(f_mesh);

%% Generate elementary mesh

m = g.generateMesh('mg0');

%% Add materials

m.addMaterial('m330',emdlab_mlib_es_M330_35A);
m.addMaterial('copper',emdlab_mlib_copper);

%% Assign materials

m.setMaterial('stator','m330');
m.setMaterial('rotor','m330');
m.setMaterial('sc','copper');

%% Generate full stator mesh

m.aux_cmxjcrj('stator',gv_Ns);
m.aux_cmxjcrj('sap',gv_Ns);

m.aux_cmcr( ...
    'sc', ...
    [cos(pi/gv_Ns),sin(pi/gv_Ns)], ...
    gv_Ns);

%% Generate full rotor mesh

m.aux_cmxjcrj('rotor',gv_Nr);
m.aux_cmxjcrj('rap',gv_Nr);

%% Generate circular air gap

m.aux_addCircularAirGap( ...
    'ag', ...
    0,0,gv_ORD/2, ...
    0,0,gv_ISD/2, ...
    3);

%% Automatically identify stator coil arms

% Get the actual names of all mesh zones
mzNames = m.getMeshZoneNames;

% Initialize coil arm information
coilNames   = strings(0,1);
coilCenters = zeros(0,2);

% Search for copper mesh zones
for i = 1:numel(mzNames)

    mzName = mzNames(i);

    mz = m.mzs.(mzName);

    % Ignore non-copper regions
    if ~strcmp(mz.material,'copper')
        continue;
    end

    % Get center coordinates of triangular elements
    ec = mz.getCenterOfElements;

    % Get area of triangular elements
    ea = abs(mz.getAreaOfElements);
    ea = ea(:);

    % Calculate area-weighted center of mesh zone
    center = sum(ec.*ea,1)/sum(ea);

    % Store coil arm information
    coilNames(end+1,1) = mzName;
    coilCenters(end+1,:) = center;

end

% Check number of detected coil arms
if numel(coilNames) ~= 2*gv_Ns

    error(['Expected %d coil arms, but %d copper ', ...
        'mesh zones were detected.'], ...
        2*gv_Ns,numel(coilNames));

end

%% Calculate angular position of each coil arm

coilAngles = atan2( ...
    coilCenters(:,2), ...
    coilCenters(:,1));

% Stator pole pitch
alpha_s = 2*pi/gv_Ns;

% Stator pole center angles
%
% The tc1 template is constructed from the slot
% centerline to the tooth centerline.

poleAngles = ((0:gv_Ns-1)+0.5)*alpha_s;

%% Assign each coil arm to its nearest stator pole

poleIndex = zeros(numel(coilNames),1);
relativeAngle = zeros(numel(coilNames),1);

for i = 1:numel(coilNames)

    % Wrapped angular difference
    da = coilAngles(i)-poleAngles;

    da = atan2(sin(da),cos(da));

    % Find nearest stator pole
    [~,idx] = min(abs(da));

    poleIndex(i) = idx;

    relativeAngle(i) = da(idx);

end

%% Check automatic winding identification

for i = 1:gv_Ns

    if nnz(poleIndex == i) ~= 2

        error('Stator pole %d does not have two coil arms.',i);

    end

end

%% Select phase A poles

% Phase A consists of two opposite stator poles.

poleA1 = 1;
poleA2 = poleA1+gv_Ns/2;

% Initialize current directions
coilDirections = zeros(numel(coilNames),1);

for i = 1:numel(coilNames)

    if poleIndex(i) == poleA1

        coilDirections(i) = sign(relativeAngle(i));

    elseif poleIndex(i) == poleA2

        coilDirections(i) = -sign(relativeAngle(i));

    end

end

% Indices of excited coil arms
activeCoils = find(coilDirections ~= 0);

% Check winding configuration
if numel(activeCoils) ~= 4 || ...
        sum(coilDirections) ~= 0

    error('Invalid phase A winding configuration.');

end

%% Assign coil arm colors

for i = 1:numel(coilNames)

    switch coilDirections(i)

        case 1

            % Positive current direction
            m.setMeshZoneColor( ...
                coilNames(i),255,70,70);

        case -1

            % Negative current direction
            m.setMeshZoneColor( ...
                coilNames(i),0,125,223);

        otherwise

            % Unexcited coil arms
            m.setMeshZoneColor( ...
                coilNames(i),255,137,39);

    end

end

%% Display automatically detected winding

Winding = table( ...
    coilNames, ...
    coilCenters(:,1), ...
    coilCenters(:,2), ...
    rad2deg(coilAngles), ...
    poleIndex, ...
    coilDirections, ...
    'VariableNames', ...
    {'MeshZone','X_mm','Y_mm','Angle_deg', ...
     'Pole','CurrentDirection'});

disp(Winding);

%% Visualize mesh

m.showg;
m.showmzs;

%% Create magneto-static solver

s = emdlab_solvers_ms2d_tl3_ihnl(m);

s.setLengthUnit('mm');
s.setDepth(gv_Lstk);

%% Define phase A

s.defineCoil('PhaseA');

%% Assign excited coil arms to phase A

for i = activeCoils(:)'

    s.addMeshZone2Coil( ...
        'PhaseA', ...
        char(coilNames(i)), ...
        Nturns, ...
        coilDirections(i));

end

%% Apply phase A current

s.setCoilCurrent('PhaseA',Ia);

%% Apply magnetic boundary conditions

s.setAzBC(m.getfbn,0);

%% Solve magneto-static problem

tic;

s.solve();

solutionTime = toc;

%% Visualize magnetic field distribution

s.gui;

s.plotBmagF(10);

%% Plot radial and tangential air gap flux densities

r_ag = gv_ISD/2-gv_gap/2;

s.plotBrBtOnCircle(0,0,r_ag,1000);

%% Extract air gap flux density

theta = linspace(0,2*pi,1001);

x = r_ag*cos(theta);
y = r_ag*sin(theta);

[Bx,By] = s.getBxByOnPoints(x,y);

Bx = reshape(Bx,size(theta));
By = reshape(By,size(theta));

% Cartesian to cylindrical transformation
Br = Bx.*cos(theta)+By.*sin(theta);
Bt = -Bx.*sin(theta)+By.*cos(theta);

Bmag = hypot(Br,Bt);

%% Plot air gap flux density waveforms

figure('Color','w');

hold on;
box on;
grid on;

plot(rad2deg(theta),Br,'LineWidth',1.5);
plot(rad2deg(theta),Bt,'LineWidth',1.5);
plot(rad2deg(theta),Bmag,'--','LineWidth',1.5);

xlabel('Mechanical angle [deg]');
ylabel('Magnetic flux density [T]');

legend('B_r','B_t','|B|','Location','best');

title('Air gap flux density under phase A excitation');

xlim([0,360]);
xticks(0:45:360);

set(gca,'FontSize',12);

%% Display results

fprintf('\n');
fprintf('8/6 SRM MAGNETO-STATIC ANALYSIS\n');
fprintf('--------------------------------------\n');

fprintf('Phase current          : %.2f A\n',Ia);
fprintf('Turns per pole         : %d\n',Nturns);
fprintf('Ampere-turns per pole  : %.2f At\n',Nturns*Ia);
fprintf('Excited coil arms      : %d\n',numel(activeCoils));
fprintf('Maximum radial B       : %.4f T\n',max(abs(Br)));
fprintf('Maximum tangential B   : %.4f T\n',max(abs(Bt)));
fprintf('Maximum air gap B      : %.4f T\n',max(Bmag));
fprintf('Solution time          : %.4f s\n',solutionTime);