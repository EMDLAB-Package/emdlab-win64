% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template: linear surface-mounted
% permanent magnet motor (SPM)
%
% Input parameters:
%   g          : 2D geometry database
%   wpole      : Rotor pole width [mm]
%   dry        : Rotor yoke thickness [mm]
%   dm         : Permanent magnet thickness [mm]
%   xShift     : Horizontal displacement [mm]
%   yShift     : Vertical displacement [mm]
%   mirrorFlag : Mirror geometry with respect to the x-axis
%   name1      : Rotor core face name
%   name2      : Permanent magnet face name
%
% The template generates one half of a linear rotor pole,
% including the rotor iron core and permanent magnet.

function emdlab_g2d_lib_rm_spm101(g, wpole, dry, dm, xShift, yShift, mirrorFlag, name1, name2)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    wpole = 20;
    dry = 5;
    dm = 4;
    xShift = 0;
    yShift = 0;
    mirrorFlag = false;
    name1 = 'rotor';
    name2 = 'magnet';

end

% check number of input arguments
if ~debugMode && nargin ~= 9
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});
validateattributes(wpole,{'double'},{'scalar','real','finite','positive'});
validateattributes(dry,{'double'},{'scalar','real','finite','positive'});
validateattributes(dm,{'double'},{'scalar','real','finite','positive'});
validateattributes(xShift,{'double'},{'scalar','real','finite'});
validateattributes(yShift,{'double'},{'scalar','real','finite'});
validateattributes(mirrorFlag,{'logical'},{'scalar'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});

% check face names
if strcmp(name1,name2)
    error('Rotor and magnet face names must be different.');
end

% calculate half-pole width
whp = wpole/2;

% define geometry points

% rotor yoke bottom edge
x1 = 0;
y1 = 0;

x2 = whp;
y2 = 0;

% rotor yoke and magnet interface
x3 = whp;
y3 = dry;

x4 = 0;
y4 = dry;

% permanent magnet outer surface
x5 = whp;
y5 = dry+dm;

x6 = 0;
y6 = dry+dm;

% mirror geometry with respect to the x-axis
if mirrorFlag

    y1 = -y1;
    y2 = -y2;
    y3 = -y3;
    y4 = -y4;
    y5 = -y5;
    y6 = -y6;

end

% add points to the geometry database
% apply horizontal and vertical displacements
p1 = g.addPoint(x1+xShift,y1+yShift);
p2 = g.addPoint(x2+xShift,y2+yShift);
p3 = g.addPoint(x3+xShift,y3+yShift);
p4 = g.addPoint(x4+xShift,y4+yShift);
p5 = g.addPoint(x5+xShift,y5+yShift);
p6 = g.addPoint(x6+xShift,y6+yShift);

% add straight edges

% rotor core edges
e1 = g.addSegment(p1,p2);
e2 = g.addSegment(p2,p3);
e3 = g.addSegment(p3,p4);
e4 = g.addSegment(p4,p1);

% permanent magnet edges
e5 = g.addSegment(p3,p5);
e6 = g.addSegment(p5,p6);
e7 = g.addSegment(p6,p4);

% add closed loops (counterclockwise orientation)
if mirrorFlag

    % mirrored rotor core
    l1 = g.addLoop(-e1,-e4,-e3,-e2);

    % mirrored permanent magnet
    l2 = g.addLoop(-e5,e3,-e7,-e6);

else

    % rotor core
    l1 = g.addLoop(e1,e2,e3,e4);

    % permanent magnet
    l2 = g.addLoop(e5,e6,e7,-e3);

end

% add faces
g.addFace(name1,l1);
g.addFace(name2,l2);

% set face colors
g.setFaceColor(name1,200,200,200);
g.setFaceColor(name2,160,78,146);

% visualize geometry in debug mode
if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end