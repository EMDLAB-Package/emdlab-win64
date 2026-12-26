% EMDLAB: Electrical Machines Design Laboratory
% Rotor and magnet geometry template for inner-rotor IPM machines
% Single-layer interior permanent magnet with an extended air pocket
%
% This function creates a half-pole geometry consisting of:
%   1. Rotor iron region
%   2. Rectangular permanent magnet region
%   3. Rotor air pocket region
%
% The permanent magnet is embedded inside the rotor iron.
% The outer boundary of the air pocket is a circular arc
% concentric with the rotor.
%
% The air pocket side is parallel to the half-pole pitch
% boundary. A tangential rib is maintained between the air
% pocket and the outer rotor surface.
%
% The air pocket extends beyond the outer permanent magnet
% corner by a distance t0 parallel to the pole centerline.
%
% Two central radial rib configurations are supported:
%   1. Without a central radial rib (wrrib = 0)
%   2. With a central radial rib (wrrib > 0)
%
% Setting t0 = 0 produces the geometry of rm_ipm1.
%
% INPUTS:
%   g       : EMDLAB geometry database
%   ID      : Inner rotor diameter
%   OD      : Outer rotor diameter
%   p       : Total number of rotor poles
%   dm      : Permanent magnet thickness measured parallel
%             to the pole centerline
%   wtrib   : Tangential rib thickness measured radially
%   wrrib   : Total central radial rib width
%             Set to zero to eliminate the central radial rib
%   bm0     : Total iron bridge width between adjacent air
%             pockets measured perpendicular to the pole boundary
%   t0      : Air pocket extension beyond the outer permanent
%             magnet corner measured parallel to the pole centerline
%   name1   : Name of rotor iron face
%   name2   : Name of permanent magnet face
%   name3   : Name of rotor air pocket face
%
% GEOMETRICAL RELATIONS:
%   Pole pitch angle       = 2*pi/p
%   Half-pole pitch angle  = pi/p
%   Air pocket radius      = OD/2-wtrib
%   Half radial rib width  = wrrib/2
%   Half bridge width      = bm0/2
%   Total horizontal distance between p7 and p10 = dm+t0
%
% All length parameters must have consistent units.
% All geometry loops are created in the counterclockwise direction.
%
% EXAMPLE:
%   g = emdlab_g2d_db;
%   emdlab_g2d_lib_rm_ipm2(g,50,90,8,4,1,1,3,1,...
%                          'rotor','magnet','rap');
%
% EXAMPLE WITHOUT A CENTRAL RADIAL RIB:
%   g = emdlab_g2d_db;
%   emdlab_g2d_lib_rm_ipm2(g,50,90,8,4,1,0,3,1,...
%                          'rotor','magnet','rap');
%
% DEBUG:
%   emdlab_g2d_lib_rm_ipm2

function emdlab_g2d_lib_rm_ipm2(g,ID,OD,p,dm,wtrib,wrrib,bm0,t0,...
                                name1,name2,name3)

%% Default arguments for debugging

debugMode = nargin == 0;

if debugMode

    g     = emdlab_g2d_db;
    ID    = 50;
    OD    = 90;
    p     = 8;
    dm    = 4;
    wtrib = 1;
    wrrib = 0;
    bm0   = 3;
    t0    = 1;

    name1 = 'rotor';
    name2 = 'magnet';
    name3 = 'rap';

elseif nargin ~= 12

    error('EMDLAB:rm_ipm2:InvalidInputCount', ...
        'The function requires either zero or twelve arguments.');

end

%% Input validation

validateattributes(g,{'emdlab_g2d_db'},{'scalar'}, ...
    mfilename,'g',1);

% Common attributes for geometrical dimensions
attrs = {'real','scalar','finite','positive'};

validateattributes(ID,{'numeric'},attrs,mfilename,'ID',2);
validateattributes(OD,{'numeric'},attrs,mfilename,'OD',3);

validateattributes(p,{'numeric'}, ...
    {'real','scalar','finite','integer','>=',2}, ...
    mfilename,'p',4);

validateattributes(dm,{'numeric'},attrs,mfilename,'dm',5);
validateattributes(wtrib,{'numeric'},attrs,mfilename,'wtrib',6);

validateattributes(wrrib,{'numeric'}, ...
    {'real','scalar','finite','nonnegative'}, ...
    mfilename,'wrrib',7);

validateattributes(bm0,{'numeric'},attrs,mfilename,'bm0',8);

validateattributes(t0,{'numeric'}, ...
    {'real','scalar','finite','nonnegative'}, ...
    mfilename,'t0',9);

% Validate face names
validateattributes(name1,{'char'}, ...
    {'row','nonempty'},mfilename,'name1',10);

validateattributes(name2,{'char'}, ...
    {'row','nonempty'},mfilename,'name2',11);

validateattributes(name3,{'char'}, ...
    {'row','nonempty'},mfilename,'name3',12);

% Check for empty or whitespace-only face names
faceNames = {name1,name2,name3};

if any(cellfun(@(s) isempty(strtrim(s)),faceNames))
    error('EMDLAB:rm_ipm2:InvalidFaceName', ...
        'Face names must not contain only whitespace.');
end

% Face names must be distinct
if numel(unique(faceNames)) ~= 3
    error('EMDLAB:rm_ipm2:DuplicateFaceNames', ...
        'The three face names must be distinct.');
end

%% Convert numerical inputs to double precision

ID    = double(ID);
OD    = double(OD);
p     = double(p);
dm    = double(dm);
wtrib = double(wtrib);
wrrib = double(wrrib);
bm0   = double(bm0);
t0    = double(t0);

%% Fundamental geometrical dimensions

% Inner rotor radius
Ri = ID/2;

% Outer rotor radius
Ro = OD/2;

% Radius of the outer air pocket boundary
r = Ro-wtrib;

% Half of the central radial rib width
yr = wrrib/2;

% Half of the interpole iron bridge width
yb = bm0/2;

% Total horizontal distance between points p7 and p10
dt = dm+t0;

% Rotor pole pitch angle
alpha_p = 2*pi/p;

% Half-pole pitch angle
alpha_h = alpha_p/2;

% Geometrical tolerance
tol = max(g.gtol,100*eps(Ro));

% Flag indicating the presence of a central radial rib
hasRadialRib = wrrib > 0;

% Flag indicating the presence of an air pocket extension
hasExtension = t0 > 0;

%% Basic geometry feasibility checks

% Check rotor diameters
if Ro <= Ri
    error('EMDLAB:rm_ipm2:InvalidDiameters', ...
        'OD must be greater than ID.');
end

% Check minimum geometrical dimensions
if min([Ri,dm,wtrib,yb]) <= tol
    error('EMDLAB:rm_ipm2:InvalidDimensions', ...
        'Geometrical dimensions must exceed the geometrical tolerance.');
end

% Check central radial rib width
if hasRadialRib && yr <= tol
    error('EMDLAB:rm_ipm2:InvalidRadialRibWidth', ...
        ['The radial rib width must be zero or greater than ', ...
         'twice the geometrical tolerance.']);
end

% Check air pocket extension
if hasExtension && t0 <= tol
    error('EMDLAB:rm_ipm2:InvalidAirPocketExtension', ...
        ['The air pocket extension must be zero or greater ', ...
         'than the geometrical tolerance.']);
end

% Check available rotor radial thickness
if r-Ri <= tol
    error('EMDLAB:rm_ipm2:InvalidTangentialRibThickness', ...
        'Tangential rib thickness exceeds the rotor radial thickness.');
end

% Maximum available interpole iron bridge width
bm0_max = 2*r*sin(alpha_h);

if bm0 >= bm0_max
    error('EMDLAB:rm_ipm2:InvalidBridgeWidth', ...
        'Interpole bridge width must be smaller than %.6g.',bm0_max);
end

%% Angular dimensions and unit vectors

% Unit vector along the pole centerline
up = [1,0];

% Unit vector along the pole boundary
ub = [cos(alpha_h),sin(alpha_h)];

% Unit normal vector of the pole boundary
nb = [-sin(alpha_h),cos(alpha_h)];

%% Calculate rotor boundary points

% Point at the inner rotor radius on the pole centerline
p1 = Ri*up;

% Point at the outer rotor radius on the pole centerline
p4 = Ro*up;

% Point at the outer rotor radius on the pole boundary
p5 = Ro*ub;

% Point at the inner rotor radius on the pole boundary
p6 = Ri*ub;

%% Analytical calculation of point p9

% The air pocket side is parallel to the pole boundary.
%
% Its reference line is defined by:
%
%   dot(nb,p) = -yb
%
% Any point on this line can be expressed as:
%
%   p = t*ub-yb*nb
%
% Point p9 is located on the circular air pocket boundary:
%
%   dot(p9,p9) = r^2
%
% Since ub and nb are perpendicular unit vectors:
%
%   t9^2+yb^2 = r^2
%
% Therefore:
%
%   t9 = sqrt(r^2-yb^2)

% Projection of point p9 along the pole boundary
t9 = sqrt(r^2-yb^2);

% Intersection of the air pocket side and circular boundary
p9 = t9*ub-yb*nb;

% Angular position of point p9
theta9 = atan2(p9(2),p9(1));

%% Analytical calculation of points p7, p8 and p10

% Point p7 is located on the air pocket side:
%
%   dot(nb,p7) = -yb
%
% The permanent magnet thickness and air pocket extension
% are measured parallel to the pole centerline.
%
% Therefore:
%
%   p8  = p7+dm*up
%   p10 = p8+t0*up
%
% Consequently:
%
%   p10 = p7+(dm+t0)*up
%
% Taking the scalar product with nb gives:
%
%   dot(nb,p10) = dot(nb,p7)+(dm+t0)*dot(nb,up)
%
% Since dot(nb,up) = -sin(alpha_h):
%
%   dot(nb,p10) = -yb-(dm+t0)*sin(alpha_h)
%
% Define the perpendicular offset of point p10 from the
% pole boundary as:
%
%   h10 = yb+(dm+t0)*sin(alpha_h)
%
% Point p10 is also located on the circular air pocket boundary:
%
%   dot(p10,p10) = r^2
%
% Consequently:
%
%   t10 = sqrt(r^2-h10^2)
%
%   p10 = t10*ub-h10*nb
%
%   p7 = p10-(dm+t0)*up
%
%   p8 = p7+dm*up

% Perpendicular offset of point p10 from the pole boundary
h10 = yb+dt*sin(alpha_h);

% Check available space for the magnet and air pocket
if r-h10 <= tol
    error('EMDLAB:rm_ipm2:InvalidMagnetGeometry', ...
        ['The specified magnet thickness, air pocket extension ', ...
         'and bridge width produce an infeasible geometry.']);
end

% Projection of point p10 along the pole boundary
t10 = sqrt(r^2-h10^2);

% Intersection of the horizontal air pocket boundary
% and the circular air pocket boundary
p10 = t10*ub-h10*nb;

% Inner corner of the permanent magnet
p7 = p10-dt*up;

% Outer corner of the permanent magnet
p8 = p7+dm*up;

% Eliminate numerical discrepancies when t0 is zero
if ~hasExtension
    p8 = p10;
end

% Angular positions of the characteristic points
theta7  = atan2(p7(2),p7(1));
theta8  = atan2(p8(2),p8(1));
theta10 = atan2(p10(2),p10(1));

%% Calculate remaining permanent magnet points

% Inner magnet corner adjacent to the central radial rib
p2 = [p7(1),yr];

% Outer magnet corner adjacent to the central radial rib
p3 = [p8(1),yr];

%% Calculate permanent magnet dimensions

% Permanent magnet thickness
hm = p8(1)-p7(1);

% Permanent magnet width in the half-pole geometry
wm = p7(2)-yr;

% Maximum allowable central radial rib width
wrrib_max = 2*p7(2);

% Check available magnet width
if wrrib_max <= 2*tol
    error('EMDLAB:rm_ipm2:InvalidMagnetWidth', ...
        ['No space is available for the permanent magnet. ', ...
         'Reduce the magnet thickness, air pocket extension ', ...
         'or bridge width.']);
end

% Check maximum central radial rib width
if wrrib_max-wrrib <= 2*tol
    error('EMDLAB:rm_ipm2:ExcessiveRadialRibWidth', ...
        'Central radial rib width must be smaller than %.6g.', ...
        wrrib_max);
end

% Check permanent magnet thickness
if hm <= tol
    error('EMDLAB:rm_ipm2:InvalidMagnetThickness', ...
        'The calculated permanent magnet thickness is too small.');
end

% Check permanent magnet width
if wm <= tol
    error('EMDLAB:rm_ipm2:InvalidMagnetWidth', ...
        'The calculated permanent magnet width is too small.');
end

% Check consistency of the specified magnet thickness
if abs(hm-dm) > tol
    error('EMDLAB:rm_ipm2:InconsistentMagnetThickness', ...
        'The calculated magnet thickness is inconsistent.');
end

%% Check rotor yoke thickness

% The closest point of the rectangular permanent magnet
% to the rotor center is point p2.
%
% The minimum radial clearance between the permanent magnet
% and the inner rotor boundary is:
%
%   hy = norm(p2)-Ri

% Check horizontal position of the inner magnet boundary
if p7(1) <= tol
    error('EMDLAB:rm_ipm2:InvalidMagnetPosition', ...
        'The inner magnet boundary is outside the half-pole geometry.');
end

% Radial position of point p2
R2 = hypot(p2(1),p2(2));

% Minimum rotor yoke thickness
hy = R2-Ri;

% Check minimum rotor yoke thickness
if hy <= tol
    error('EMDLAB:rm_ipm2:InvalidYokeThickness', ...
        ['The permanent magnet intersects the inner rotor ', ...
         'boundary. Reduce the magnet thickness, air pocket ', ...
         'extension or ID.']);
end

%% Check air pocket extension

% Calculate the horizontal air pocket extension
L810 = p10(1)-p8(1);

% Check consistency of the air pocket extension
if abs(L810-t0) > tol
    error('EMDLAB:rm_ipm2:InconsistentAirPocketExtension', ...
        'The calculated air pocket extension is inconsistent.');
end

% Check horizontal alignment of points p7, p8 and p10
if abs(p7(2)-p8(2)) > tol || abs(p8(2)-p10(2)) > tol
    error('EMDLAB:rm_ipm2:InvalidAirPocketAlignment', ...
        'Points p7, p8 and p10 must be horizontally aligned.');
end

% Check air pocket extension length
if hasExtension && L810 <= tol
    error('EMDLAB:rm_ipm2:InsufficientAirPocketExtension', ...
        'The available air pocket extension is too small.');
end

%% Additional geometry feasibility checks

% Check angular position of point p7
if theta7 <= 0 || theta7 >= alpha_h
    error('EMDLAB:rm_ipm2:InvalidPointP7', ...
        'Point p7 is outside the half-pole geometry.');
end

% Check angular position of point p8
if theta8 <= 0 || theta8 >= alpha_h
    error('EMDLAB:rm_ipm2:InvalidPointP8', ...
        'Point p8 is outside the half-pole geometry.');
end

% Check angular position of point p9
if theta9 <= 0 || theta9 >= alpha_h
    error('EMDLAB:rm_ipm2:InvalidPointP9', ...
        'Point p9 is outside the half-pole geometry.');
end

% Check angular position of point p10
if theta10 <= 0 || theta10 >= alpha_h
    error('EMDLAB:rm_ipm2:InvalidPointP10', ...
        'Point p10 is outside the half-pole geometry.');
end

% Check angular extent of the air pocket arc
if r*(theta9-theta10) <= tol
    error('EMDLAB:rm_ipm2:InvalidAirPocketAngle', ...
        'The angular extent of the air pocket is too small.');
end

% Calculate the length of the straight air pocket side
L79 = dot(p9-p7,ub);

% Check air pocket side length
if L79 <= tol
    error('EMDLAB:rm_ipm2:InvalidAirPocketLength', ...
        'The available air pocket side length is too small.');
end

% Check the perpendicular distance between the air pocket
% side and the pole boundary
if abs(dot(nb,p7)+yb) > tol || abs(dot(nb,p9)+yb) > tol
    error('EMDLAB:rm_ipm2:InconsistentBridgeWidth', ...
        'The calculated interpole bridge width is inconsistent.');
end

% Check radial position of point p3
R3 = hypot(p3(1),p3(2));

if r-R3 <= tol
    error('EMDLAB:rm_ipm2:InvalidOuterMagnetCorner', ...
        'Point p3 must be inside the air pocket circle.');
end

% Check radial position of point p7
R7 = hypot(p7(1),p7(2));

if r-R7 <= tol
    error('EMDLAB:rm_ipm2:InvalidInnerMagnetCorner', ...
        'Point p7 must be inside the air pocket circle.');
end

% Check radial position of point p8
R8 = hypot(p8(1),p8(2));

if hasExtension && r-R8 <= tol
    error('EMDLAB:rm_ipm2:InvalidMagnetClearance', ...
        'Point p8 must be inside the air pocket circle.');
end

%% Check circular air pocket boundary

% Check consistency of the calculated air pocket radius
if abs(norm(p10)-r) > tol || abs(norm(p9)-r) > tol
    error('EMDLAB:rm_ipm2:InconsistentAirPocketRadius', ...
        'The calculated air pocket radius is inconsistent.');
end

% Check minimum tangential rib thickness
if Ro-max(norm(p10),norm(p9)) <= tol
    error('EMDLAB:rm_ipm2:InsufficientTangentialRib', ...
        'The available tangential rib thickness is too small.');
end

%% Check rectangular permanent magnet geometry

% Check parallelism between opposing magnet boundaries
if abs(p2(1)-p7(1)) > tol || abs(p3(1)-p8(1)) > tol
    error('EMDLAB:rm_ipm2:InvalidMagnetGeometry', ...
        'The permanent magnet boundaries are not parallel.');
end

% Check equality of the upper and lower magnet thicknesses
if abs(norm(p3-p2)-norm(p8-p7)) > tol
    error('EMDLAB:rm_ipm2:InconsistentMagnetDimensions', ...
        'The permanent magnet must have a constant thickness.');
end

%% Check distances between geometrical points

% Assemble point coordinates
P = [p1;
     p2;
     p3;
     p4;
     p5;
     p6;
     p7;
     p8;
     p9];

% Point p10 coincides with p8 when the extension is zero
if hasExtension
    P = [P;p10];
end

% Check for invalid coordinates
if any(~isfinite(P(:)))
    error('EMDLAB:rm_ipm2:InvalidCoordinates', ...
        'The calculated geometrical coordinates must be finite.');
end

% Check for coincident or nearly coincident points
for i = 1:size(P,1)-1

    distances = vecnorm(P(i+1:end,:)-P(i,:),2,2);

    if any(distances <= tol)
        error('EMDLAB:rm_ipm2:CoincidentPoints', ...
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
p8 = g.addPoint(p8);
p9 = g.addPoint(p9);

% Air pocket extension endpoint
if hasExtension
    p10 = g.addPoint(p10);
else
    p10 = p8;
end

%% Create geometry edges, loops and faces

if ~hasRadialRib

    %% Geometry without a central radial rib

    % Rotor yoke boundary on the pole centerline
    e1 = g.addSegment(p1,p2);

    % Permanent magnet boundary on the pole centerline
    e2 = g.addSegment(p2,p3);

    % Outer rotor iron boundary on the pole centerline
    e3 = g.addSegment(p3,p4);

    % Outer rotor circular boundary
    e4 = g.addArc(o,p4,p5,1);

    % Half-pole pitch boundary
    e5 = g.addSegment(p5,p6);

    % Inner rotor circular boundary
    e6 = g.addArc(o,p6,p1,0);

    % Outer permanent magnet boundary
    e7 = g.addSegment(p3,p8);

    % Interface between the permanent magnet and air pocket
    e8 = g.addSegment(p8,p7);

    % Inner permanent magnet boundary
    e9 = g.addSegment(p7,p2);

    % Circular air pocket boundary
    e10 = g.addArc(o,p10,p9,1);

    % Straight air pocket boundary
    e11 = g.addSegment(p9,p7);

    if hasExtension

        % Horizontal air pocket extension
        e12 = g.addSegment(p8,p10);

        % Rotor iron loop
        l1 = g.addLoop(e1,-e9,-e11,-e10,-e12,-e7,e3,e4,e5,e6);

        % Permanent magnet loop
        l2 = g.addLoop(e2,e7,e8,e9);

        % Rotor air pocket loop
        l3 = g.addLoop(-e8,e12,e10,e11);

    else

        % Rotor iron loop
        l1 = g.addLoop(e1,-e9,-e11,-e10,-e7,e3,e4,e5,e6);

        % Permanent magnet loop
        l2 = g.addLoop(e2,e7,e8,e9);

        % Rotor air pocket loop
        l3 = g.addLoop(-e8,e10,e11);

    end

    % Create rotor iron face
    g.addFace(name1,l1);

    % Create permanent magnet face
    g.addFace(name2,l2);

    % Create rotor air pocket face
    g.addFace(name3,l3);

else

    %% Geometry with a central radial rib

    % Rotor boundary on the pole centerline
    e1 = g.addSegment(p1,p4);

    % Outer rotor circular boundary
    e2 = g.addArc(o,p4,p5,1);

    % Half-pole pitch boundary
    e3 = g.addSegment(p5,p6);

    % Inner rotor circular boundary
    e4 = g.addArc(o,p6,p1,0);

    % Permanent magnet boundary adjacent to the radial rib
    e5 = g.addSegment(p2,p3);

    % Outer permanent magnet boundary
    e6 = g.addSegment(p3,p8);

    % Interface between the permanent magnet and air pocket
    e7 = g.addSegment(p8,p7);

    % Inner permanent magnet boundary
    e8 = g.addSegment(p7,p2);

    % Circular air pocket boundary
    e9 = g.addArc(o,p10,p9,1);

    % Straight air pocket boundary
    e10 = g.addSegment(p9,p7);

    if hasExtension

        % Horizontal air pocket extension
        e11 = g.addSegment(p8,p10);

        % Outer rotor iron loop
        l1 = g.addLoop(e1,e2,e3,e4);

        % Inner loop containing the magnet and air pocket
        l2 = g.addLoop(e5,e6,e11,e9,e10,e8);

        % Permanent magnet loop
        l3 = g.addLoop(e5,e6,e7,e8);

        % Rotor air pocket loop
        l4 = g.addLoop(e9,e10,-e7,e11);

    else

        % Outer rotor iron loop
        l1 = g.addLoop(e1,e2,e3,e4);

        % Inner loop containing the magnet and air pocket
        l2 = g.addLoop(e5,e6,e9,e10,e8);

        % Permanent magnet loop
        l3 = g.addLoop(e5,e6,e7,e8);

        % Rotor air pocket loop
        l4 = g.addLoop(e9,e10,-e7);

    end

    % Create rotor iron face with an internal hole
    g.addFace(name1,l1,l2);

    % Create permanent magnet face
    g.addFace(name2,l3);

    % Create rotor air pocket face
    g.addFace(name3,l4);

end

%% Assign face colors

% Rotor iron: gray
g.setFaceColor(name1,200,200,200);

% Permanent magnet: purple
g.setFaceColor(name2,160,78,146);

% Rotor air pocket: cyan
g.setFaceColor(name3,0,255,255);

%% Visualization for debugging

if debugMode

    g.showSketch;
    g.showFaces;

end

end