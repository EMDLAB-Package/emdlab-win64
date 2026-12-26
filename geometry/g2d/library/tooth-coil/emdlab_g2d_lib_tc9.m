% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template for inner-rotor machines
%
% This function creates a half-slot geometry with a constant slot width
% and radially stacked rectangular conductors consisting of:
%   1. Stator iron region
%   2. Individual rectangular conductor regions
%   3. Stator air pocket and conductor insulation region
%
% INPUTS:
%   g       : EMDLAB geometry database
%   ID      : Inner stator diameter
%   OD      : Outer stator diameter
%   Ns      : Number of stator slots
%   Nc      : Number of rectangular conductors per slot
%   wc      : Circumferential width of each conductor
%   dc      : Radial thickness of each conductor
%   bs0     : Slot opening width
%   hs0     : Slot opening height along the slot centerline
%   tta     : Tooth tip angle in degrees
%   h0x     : Radial insulation thickness between adjacent conductors
%             and at both ends of the conductor stack
%   h0y     : Circumferential insulation thickness between the
%             conductor and each slot side
%   name1   : Name of stator iron face
%   name2   : Base name of rectangular conductor faces
%   name3   : Name of stator air pocket and insulation face
%
% GEOMETRICAL RELATIONS:
%   Slot width = wc + 2*h0y
%   Rectangular slot depth = Nc*dc + (Nc+1)*h0x
%
% The conductors are numbered from the slot opening toward the
% slot bottom. For example, if name2 is 'sc' and Nc is 4, the
% conductor faces are named 'sc1', 'sc2', 'sc3' and 'sc4'.
%
% The slot opening is located at the inner stator diameter.
% All length parameters must have consistent units.
% All geometry loops are created in the counterclockwise direction.
%
% EXAMPLE:
%   g = emdlab_g2d_db;
%   emdlab_g2d_lib_tc9(g,80,120,18,4,6,3,2,0.5,15,0.3,0.3,...
%                      'stator','sc','sap');
%
% DEBUG:
%   emdlab_g2d_lib_tc9

function emdlab_g2d_lib_tc9(g,ID,OD,Ns,Nc,wc,dc,bs0,hs0,tta,...
                            h0x,h0y,name1,name2,name3)

%% Default arguments for debugging

debugMode = nargin == 0;

if debugMode

    g    = emdlab_g2d_db;
    ID   = 80;
    OD   = 120;
    Ns   = 18;
    Nc   = 4;
    wc   = 6;
    dc   = 3;
    bs0  = 2;
    hs0  = 0.5;
    tta  = 15;
    h0x  = 0.3;
    h0y  = 0.3;

    name1 = 'stator';
    name2 = 'sc';
    name3 = 'sap';

elseif nargin ~= 15

    error('EMDLAB:tc9:InvalidInputCount', ...
        'The function requires either zero or fifteen arguments.');

end

%% Input validation

validateattributes(g,{'emdlab_g2d_db'},{'scalar'}, ...
    mfilename,'g',1);

% Common attributes for geometrical dimensions
attrs = {'real','scalar','finite','positive'};

validateattributes(ID,{'numeric'},attrs,mfilename,'ID',2);
validateattributes(OD,{'numeric'},attrs,mfilename,'OD',3);

validateattributes(Ns,{'numeric'}, ...
    {'real','scalar','finite','integer','>=',2}, ...
    mfilename,'Ns',4);

validateattributes(Nc,{'numeric'}, ...
    {'real','scalar','finite','integer','positive'}, ...
    mfilename,'Nc',5);

validateattributes(wc,{'numeric'},attrs,mfilename,'wc',6);
validateattributes(dc,{'numeric'},attrs,mfilename,'dc',7);
validateattributes(bs0,{'numeric'},attrs,mfilename,'bs0',8);
validateattributes(hs0,{'numeric'},attrs,mfilename,'hs0',9);

validateattributes(tta,{'numeric'}, ...
    {'real','scalar','finite','>=',0,'<',90}, ...
    mfilename,'tta',10);

validateattributes(h0x,{'numeric'},attrs,mfilename,'h0x',11);
validateattributes(h0y,{'numeric'},attrs,mfilename,'h0y',12);

% Validate face names
validateattributes(name1,{'char'}, ...
    {'row','nonempty'},mfilename,'name1',13);

validateattributes(name2,{'char'}, ...
    {'row','nonempty'},mfilename,'name2',14);

validateattributes(name3,{'char'}, ...
    {'row','nonempty'},mfilename,'name3',15);

% Check for empty or whitespace-only face names
faceNames = {name1,name2,name3};

if any(cellfun(@(s) isempty(strtrim(s)),faceNames))
    error('EMDLAB:tc9:InvalidFaceName', ...
        'Face names must not contain only whitespace.');
end

% Face names must be distinct
if numel(unique(faceNames)) ~= 3
    error('EMDLAB:tc9:DuplicateFaceNames', ...
        'The three face names must be distinct.');
end

%% Convert numerical inputs to double precision

ID  = double(ID);
OD  = double(OD);
Ns  = double(Ns);
Nc  = double(Nc);
wc  = double(wc);
dc  = double(dc);
bs0 = double(bs0);
hs0 = double(hs0);
tta = double(tta);
h0x = double(h0x);
h0y = double(h0y);

%% Fundamental geometrical dimensions

% Inner stator radius
Ri = ID/2;

% Outer stator radius
Ro = OD/2;

% Stator slot pitch angle
alpha_s = 2*pi/Ns;

% Half-slot pitch angle
alpha_h = alpha_s/2;

% Tooth tip angle in radians
tta = deg2rad(tta);

% Total slot width including conductor insulation
ws = wc+2*h0y;

% Total rectangular slot depth including conductor insulation
ds = Nc*dc+(Nc+1)*h0x;

% Half-slot width
ys = ws/2;

% Geometrical tolerance
tol = max(g.gtol,100*eps(Ro));

%% Basic geometry feasibility checks

% Check stator diameters
if Ro <= Ri
    error('EMDLAB:tc9:InvalidDiameters', ...
        'OD must be greater than ID.');
end

% Check minimum geometrical dimensions
if min([Ri,wc/2,dc,bs0/2,hs0,h0x,h0y]) <= tol
    error('EMDLAB:tc9:InvalidDimensions', ...
        'Geometrical dimensions must exceed the geometrical tolerance.');
end

% Check slot opening width
if (ws-bs0)/2 <= tol
    error('EMDLAB:tc9:InvalidSlotOpeningWidth', ...
        'Slot opening width must be smaller than the slot width.');
end

% Maximum available slot opening width
bs0_max = 2*Ri*sin(alpha_h);

if bs0 >= bs0_max
    error('EMDLAB:tc9:InvalidSlotOpeningWidth', ...
        'Slot opening width must be smaller than %.6g.',bs0_max);
end

%% Angular dimensions

% Half of the slot opening angle
theta1 = asin(bs0/(2*Ri));

% Unit vector along the tooth centerline
ut = [cos(alpha_h),sin(alpha_h)];

% Unit normal vector of the tooth centerline
nt = [-ut(2),ut(1)];

%% Calculate geometrical points

% Point at the inner stator radius on the slot opening boundary
p1 = Ri*[cos(theta1),sin(theta1)];

% Point at the slot opening root
p2 = p1+[hs0,0];

% Circumferential projection of the tooth tip surface
dy = (ws-bs0)/2;

% Radial projection of the tooth tip surface
dx = dy*tan(tta);

% Point at the intersection of tooth tip and slot side
p3 = p2+[dx,dy];

% Point at the intersection of slot side and slot bottom
p4 = p3+[ds,0];

% Point at the slot bottom on the slot centerline
p5 = [p4(1),0];

% Point at the outer stator radius on the slot centerline
p6 = [Ro,0];

% Point at the outer stator radius on the tooth centerline
p7 = Ro*ut;

% Point at the inner stator radius on the tooth centerline
p8 = Ri*ut;

% Point at the inner stator radius on the slot centerline
p9 = [Ri,0];

%% Additional geometry feasibility checks

% Check the calculated coordinates
if any(~isfinite([p1,p2,p3,p4,p5,p6,p7,p8,p9]))
    error('EMDLAB:tc9:InvalidCoordinates', ...
        'The calculated geometrical coordinates must be finite.');
end

% Radial position of the slot opening root
R2 = hypot(p2(1),p2(2));

% Radial position of the tooth tip
R3 = hypot(p3(1),p3(2));

% Maximum radial position of the slot bottom
R4 = hypot(p4(1),p4(2));

% Check radial position of the slot opening root
if R2-Ri <= tol
    error('EMDLAB:tc9:InvalidSlotOpeningHeight', ...
        'The slot opening root must be outside the inner stator radius.');
end

% Check radial position of the tooth tip
if R3-Ri <= tol || Ro-R3 <= tol
    error('EMDLAB:tc9:InvalidToothTip', ...
        'The tooth tip must be between the stator radii.');
end

% Minimum stator yoke thickness
hy = Ro-R4;

if hy <= tol
    error('EMDLAB:tc9:InvalidYokeThickness', ...
        'Insufficient stator yoke thickness.');
end

% Half-tooth width at the slot opening
wt1 = -dot(nt,p1);

% Half-tooth width at the slot opening root
wt2 = -dot(nt,p2);

% Half-tooth width at the beginning of the rectangular slot
wt3 = -dot(nt,p3);

% Half-tooth width at the slot bottom
wt4 = -dot(nt,p4);

% Minimum half-tooth width
wt_min = min([wt1,wt2,wt3,wt4]);

if wt_min <= tol
    error('EMDLAB:tc9:InvalidToothWidth', ...
        'The specified slot geometry produces an invalid tooth width.');
end

% Angular position of the tooth tip
theta3 = atan2(p3(2),p3(1));

if theta3 <= 0 || theta3 >= alpha_h
    error('EMDLAB:tc9:InvalidToothTipAngle', ...
        'The tooth tip is outside the half-slot geometry.');
end

% Angular position of the slot bottom
theta4 = atan2(p4(2),p4(1));

if theta4 <= 0 || theta4 >= alpha_h
    error('EMDLAB:tc9:InvalidSlotPosition', ...
        'The slot bottom is outside the half-slot geometry.');
end

%% Calculate conductor coordinates

% Radial coordinates of the inner sides of conductors
xa = p3(1)+h0x+(0:Nc-1)*(dc+h0x);

% Radial coordinates of the outer sides of conductors
xb = xa+dc;

% Half of the conductor width
yc = wc/2;

% Check radial position of the first conductor
if xa(1)-Ri <= tol
    error('EMDLAB:tc9:InvalidConductorPosition', ...
        'The first conductor must be outside the inner stator radius.');
end

% Check radial insulation thickness at the slot opening side
if xa(1)-p3(1) <= tol
    error('EMDLAB:tc9:InvalidRadialInsulation', ...
        'Insufficient insulation thickness below the conductor stack.');
end

% Check radial insulation thickness at the slot bottom
if p5(1)-xb(end) <= tol
    error('EMDLAB:tc9:InvalidRadialInsulation', ...
        'Insufficient insulation thickness at the slot bottom.');
end

% Check circumferential insulation thickness
if ys-yc <= tol
    error('EMDLAB:tc9:InvalidCircumferentialInsulation', ...
        'Insufficient insulation thickness along the slot side.');
end

% Check distances between adjacent conductors
if Nc > 1

    if any(xa(2:end)-xb(1:end-1) <= tol)
        error('EMDLAB:tc9:OverlappingConductors', ...
            'Adjacent conductors overlap or are too close.');
    end

end

%% Generate conductor face names

conductorNames = cell(1,Nc);

for i = 1:Nc
    conductorNames{i} = sprintf('%s%d',name2,i);
end

% Check conductor face names against iron and air pocket face names
if any(ismember(conductorNames,{name1,name3}))
    error('EMDLAB:tc9:DuplicateConductorNames', ...
        'A conductor face name conflicts with another face name.');
end

%% Check distances between geometrical points

% Assemble stator point coordinates
P = [p1;
     p2;
     p3;
     p4;
     p5;
     p6;
     p7;
     p8;
     p9];

% Check for coincident or nearly coincident points
for i = 1:size(P,1)-1

    distances = vecnorm(P(i+1:end,:)-P(i,:),2,2);

    if any(distances <= tol)
        error('EMDLAB:tc9:CoincidentPoints', ...
            'The specified geometry contains nearly coincident points.');
    end

end

%% Add points to EMDLAB geometry database

% Origin used as the center of circular arcs
o = g.addPoint(0,0);

% Stator geometrical points
p1 = g.addPoint(p1);
p2 = g.addPoint(p2);
p3 = g.addPoint(p3);
p4 = g.addPoint(p4);
p5 = g.addPoint(p5);
p6 = g.addPoint(p6);
p7 = g.addPoint(p7);
p8 = g.addPoint(p8);
p9 = g.addPoint(p9);

%% Create stator geometry edges

% Slot opening boundary
e1 = g.addSegment(p1,p2);

% Tooth tip boundary
e2 = g.addSegment(p2,p3);

% Slot side boundary
e3 = g.addSegment(p3,p4);

% Slot bottom boundary
e4 = g.addSegment(p4,p5);

% Stator yoke boundary on the slot centerline
e5 = g.addSegment(p5,p6);

% Outer stator circular boundary
e6 = g.addArc(o,p6,p7,1);

% Tooth centerline
e7 = g.addSegment(p7,p8);

% Inner stator circular boundary
e8 = g.addArc(o,p8,p1,0);

% Inner air pocket circular boundary
e9 = g.addArc(o,p1,p9,0);

%% Create stator iron loop

% Counterclockwise stator iron boundary
l1 = g.addLoop(e1,e2,e3,e4,e5,e6,e7,e8);

%% Create rectangular conductor geometry

% Preallocate conductor loop indices
lc = zeros(1,Nc);

% Preallocate air pocket boundary edge indices
indexList = zeros(1,4*Nc+1);

% Starting point of the first insulation segment
pPrevious = p9;

for i = 1:Nc

    % Add rectangular conductor points
    pc1 = g.addPoint(xa(i),0);
    pc2 = g.addPoint(xb(i),0);
    pc3 = g.addPoint(xb(i),yc);
    pc4 = g.addPoint(xa(i),yc);

    % Create rectangular conductor boundary
    ec1 = g.addSegment(pc1,pc2);
    ec2 = g.addSegment(pc2,pc3);
    ec3 = g.addSegment(pc3,pc4);
    ec4 = g.addSegment(pc4,pc1);

    % Create insulation segment on the slot centerline
    ec5 = g.addSegment(pPrevious,pc1);

    % Create counterclockwise conductor loop
    lc(i) = g.addLoop(ec1,ec2,ec3,ec4);

    % Update air pocket boundary
    indexList(4*i-3:4*i) = [ec5,-ec4,-ec3,-ec2];

    % Update starting point of the next insulation segment
    pPrevious = pc2;

end

% Connect the last conductor to the slot bottom
indexList(end) = g.addSegment(pPrevious,p5);

%% Create stator air pocket loop

% The air pocket includes the slot opening, conductor insulation
% and spaces between adjacent rectangular conductors.
% Shared conductor edges are traversed in the reverse direction.

l2 = g.addLoop(indexList,-e4,-e3,-e2,-e1,e9);

%% Create geometry faces

% Stator iron region
g.addFace(name1,l1);

% Individual rectangular conductor regions
for i = 1:Nc
    g.addFace(conductorNames{i},lc(i));
end

% Stator air pocket and insulation region
g.addFace(name3,l2);

%% Assign face colors

% Stator iron: gray
g.setFaceColor(name1,200,200,200);

% Rectangular conductors: orange
for i = 1:Nc
    g.setFaceColor(conductorNames{i},255,137,39);
end

% Stator air pocket and insulation: cyan
g.setFaceColor(name3,0,255,255);

%% Visualization for debugging

if debugMode

    g.showSketch;
    g.showFaces;

end

end