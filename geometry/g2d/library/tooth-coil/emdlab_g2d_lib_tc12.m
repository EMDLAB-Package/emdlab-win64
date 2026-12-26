% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template for outer-rotor machines
% Constant slot angle with an open slot
%
% This function creates a half-slot geometry consisting of:
%   1. Stator iron region
%   2. Stator coil arm region
%
% The slot sides are radial, and the slot bottom is a circular arc
% concentric with the stator. The slot width increases with radius.
%
% INPUTS:
%   g       : EMDLAB geometry database
%   ID      : Inner stator diameter
%   OD      : Outer stator diameter
%   Nslots  : Number of stator slots
%   dslot   : Radial slot depth
%   ratio   : Ratio of slot angle to stator slot pitch angle
%             The value must be between zero and one (exclusive)
%   name1   : Name of stator iron face
%   name2   : Name of stator coil arm face
%
% GEOMETRICAL RELATIONS:
%   Slot pitch angle = 2*pi/Nslots
%   Slot angle       = ratio*2*pi/Nslots
%   Tooth angle      = (1-ratio)*2*pi/Nslots
%   Slot root radius = OD/2-dslot
%   Yoke thickness   = (OD-ID)/2-dslot
%
% The slot opening is located at the outer stator diameter.
% All length parameters must have consistent units.
% All geometry loops are created in the counterclockwise direction.
%
% EXAMPLE:
%   g = emdlab_g2d_db;
%   emdlab_g2d_lib_tc12(g,80,120,18,12,0.5,...
%                       'stator','sca');
%
% DEBUG:
%   emdlab_g2d_lib_tc12

function emdlab_g2d_lib_tc12(g,ID,OD,Nslots,dslot,ratio,...
                             name1,name2)

%% Default arguments for debugging

debugMode = nargin == 0;

if debugMode

    g      = emdlab_g2d_db;
    ID     = 80;
    OD     = 120;
    Nslots = 18;
    dslot  = 12;
    ratio  = 0.5;

    name1 = 'stator';
    name2 = 'sca';

elseif nargin ~= 8

    error('EMDLAB:tc12:InvalidInputCount', ...
        'The function requires either zero or eight arguments.');

end

%% Input validation

validateattributes(g,{'emdlab_g2d_db'},{'scalar'}, ...
    mfilename,'g',1);

% Common attributes for geometrical dimensions
attrs = {'real','scalar','finite','positive'};

validateattributes(ID,{'numeric'},attrs,mfilename,'ID',2);
validateattributes(OD,{'numeric'},attrs,mfilename,'OD',3);

validateattributes(Nslots,{'numeric'}, ...
    {'real','scalar','finite','integer','>=',2}, ...
    mfilename,'Nslots',4);

validateattributes(dslot,{'numeric'},attrs,mfilename,'dslot',5);

validateattributes(ratio,{'numeric'}, ...
    {'real','scalar','finite','>',0,'<',1}, ...
    mfilename,'ratio',6);

% Validate face names
validateattributes(name1,{'char'}, ...
    {'row','nonempty'},mfilename,'name1',7);

validateattributes(name2,{'char'}, ...
    {'row','nonempty'},mfilename,'name2',8);

% Check for empty or whitespace-only face names
faceNames = {name1,name2};

if any(cellfun(@(s) isempty(strtrim(s)),faceNames))
    error('EMDLAB:tc12:InvalidFaceName', ...
        'Face names must not contain only whitespace.');
end

% Face names must be distinct
if strcmp(name1,name2)
    error('EMDLAB:tc12:DuplicateFaceNames', ...
        'The stator iron and coil arm face names must be distinct.');
end

%% Convert numerical inputs to double precision

ID     = double(ID);
OD     = double(OD);
Nslots = double(Nslots);
dslot  = double(dslot);
ratio  = double(ratio);

%% Fundamental geometrical dimensions

% Inner stator radius
Ri = ID/2;

% Outer stator radius
Ro = OD/2;

% Slot root radius
Rs = Ro-dslot;

% Stator yoke thickness
hy = Rs-Ri;

% Stator slot pitch angle
alpha_s = 2*pi/Nslots;

% Half-slot pitch angle
alpha_h = alpha_s/2;

% Stator slot angle
gamma_so = ratio*alpha_s;

% Stator tooth angle
gamma_st = alpha_s-gamma_so;

% Half-slot angle
theta_s = gamma_so/2;

% Half-tooth angle
theta_t = gamma_st/2;

% Geometrical tolerance
tol = max(g.gtol,100*eps(Ro));

%% Basic geometry feasibility checks

% Check stator diameters
if Ro <= Ri
    error('EMDLAB:tc12:InvalidDiameters', ...
        'OD must be greater than ID.');
end

% Check inner stator radius
if Ri <= tol
    error('EMDLAB:tc12:InvalidInnerRadius', ...
        'The inner stator radius is too small.');
end

% Check slot depth
if dslot <= tol
    error('EMDLAB:tc12:InvalidSlotDepth', ...
        'Slot depth must exceed the geometrical tolerance.');
end

% Check stator yoke thickness
if hy <= tol
    error('EMDLAB:tc12:InvalidYokeThickness', ...
        'Slot depth must be smaller than the stator radial thickness.');
end

%% Calculate slot and tooth widths

% Slot width at the outer stator radius
ws_tip = 2*Ro*sin(theta_s);

% Slot width at the slot root radius
ws_root = 2*Rs*sin(theta_s);

% Tooth width at the outer stator radius
wt_tip = 2*Ro*sin(theta_t);

% Tooth width at the slot root radius
wt_root = 2*Rs*sin(theta_t);

%% Additional geometry feasibility checks

% Check slot opening width
if ws_tip/2 <= tol
    error('EMDLAB:tc12:InvalidSlotOpeningWidth', ...
        'The specified slot angle ratio produces a narrow slot opening.');
end

% Check slot root width
if ws_root/2 <= tol
    error('EMDLAB:tc12:InvalidSlotRootWidth', ...
        'The slot width at the slot root is too small.');
end

% Check tooth width at the outer stator radius
if wt_tip/2 <= tol
    error('EMDLAB:tc12:InvalidToothTipWidth', ...
        'The specified slot angle ratio produces a narrow tooth tip.');
end

% Check tooth width at the slot root radius
if wt_root/2 <= tol
    error('EMDLAB:tc12:InvalidToothRootWidth', ...
        'The tooth width at the slot root is too small.');
end

%% Calculate geometrical points

% Unit vector along the slot centerline
us = [1,0];

% Unit vector along the tooth centerline
ut = [cos(alpha_h),sin(alpha_h)];

% Unit vector along the slot side
uw = [cos(theta_s),sin(theta_s)];

% Point at the outer stator radius on the slot centerline
p1 = Ro*us;

% Point at the slot root radius on the slot centerline
p2 = Rs*us;

% Point at the inner stator radius on the slot centerline
p3 = Ri*us;

% Point at the inner stator radius on the tooth centerline
p4 = Ri*ut;

% Point at the outer stator radius on the tooth centerline
p5 = Ro*ut;

% Point at the outer stator radius on the slot side
p6 = Ro*uw;

% Point at the slot root radius on the slot side
p7 = Rs*uw;

%% Check distances between geometrical points

% Assemble point coordinates
P = [p1;
     p2;
     p3;
     p4;
     p5;
     p6;
     p7];

% Check for invalid coordinates
if any(~isfinite(P(:)))
    error('EMDLAB:tc12:InvalidCoordinates', ...
        'The calculated geometrical coordinates must be finite.');
end

% Check for coincident or nearly coincident points
for i = 1:size(P,1)-1

    distances = vecnorm(P(i+1:end,:)-P(i,:),2,2);

    if any(distances <= tol)
        error('EMDLAB:tc12:CoincidentPoints', ...
            'The specified geometry contains nearly coincident points.');
    end

end

%% Add points to EMDLAB geometry database

% Origin used as the center of circular arcs
o = g.addPoint(0,0);

% Geometrical points
p1 = g.addPoint(p1);
p2 = g.addPoint(p2);
p3 = g.addPoint(p3);
p4 = g.addPoint(p4);
p5 = g.addPoint(p5);
p6 = g.addPoint(p6);
p7 = g.addPoint(p7);

%% Create geometry edges

% Slot centerline
e1 = g.addSegment(p1,p2);

% Stator yoke boundary on the slot centerline
e2 = g.addSegment(p2,p3);

% Inner stator circular boundary
e3 = g.addArc(o,p3,p4,1);

% Tooth centerline
e4 = g.addSegment(p4,p5);

% Outer stator circular boundary
e5 = g.addArc(o,p5,p6,0);

% Radial slot side
e6 = g.addSegment(p6,p7);

% Circular slot bottom
e7 = g.addArc(o,p7,p2,0);

% Circular slot opening
e8 = g.addArc(o,p6,p1,0);

%% Create geometry loops

% Stator iron region
l1 = g.addLoop(-e7,-e6,-e5,-e4,-e3,-e2);

% Stator coil arm region
l2 = g.addLoop(-e1,-e8,e6,e7);

%% Create geometry faces

g.addFace(name1,l1);
g.addFace(name2,l2);

%% Assign face colors

% Stator iron: gray
g.setFaceColor(name1,200,200,200);

% Stator coil arm: orange
g.setFaceColor(name2,255,137,39);

%% Visualization for debugging

if debugMode

    g.showSketch;
    g.showFaces;

end

end