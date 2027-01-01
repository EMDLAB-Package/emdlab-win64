% EMDLAB: Electrical Machines Design Laboratory
% Single-sided linear induction motor (LIM) geometry template
% with single-layer or double-layer three-phase winding
%
% The template generates a slotted moving primary and a stationary
% aluminum reaction rail with iron backing.
%
% The x-axis represents the direction of motion, and the centerline
% of the mechanical air gap is located at y = 0.
%
% Input parameters:
%   g     : 2D geometry database
%   p     : Number of poles
%   q     : Number of slots per pole per phase
%   Nwl   : Number of winding layers (1 or 2)
%   shp   : Coil pitch shortening in number of slots
%           (0 to 3*q-1, ignored for single-layer winding)
%   ws    : Slot width [mm]
%   wt    : Tooth width [mm]
%   ds    : Total slot depth [mm]
%   dymc  : Moving-core yoke thickness [mm]
%   Lemc  : Additional moving-core length at each end [mm]
%   mcta  : Moving-core end-face angle from vertical [deg]
%           Positive values increase the upper core length
%   dar   : Aluminum reaction rail thickness [mm]
%   dyrc  : Reaction rail back-iron thickness [mm]
%   gap   : Mechanical air-gap length [mm]
%   xL    : Ratio of domain length to maximum primary length
%   Ley   : External air padding above and below the motor [mm]
%
% Output parameters:
%   m     : Triangular mesh database (optional)
%   info  : Structure containing geometry and winding information
%
% Winding face names:
%   Single-layer winding:
%       ca_1, ca_2, ..., ca_Ns
%
%   Double-layer winding:
%       ca_1_1, ca_1_2, ..., ca_1_Ns
%       ca_2_1, ca_2_2, ..., ca_2_Ns
%
% Slot indexing runs from left to right.
% Winding layer 1 is located closest to the air gap.
%
% Other geometry face names:
%   moving_core    : Moving primary iron core
%   moving_air     : External air around the moving primary
%   rail_core      : Stationary reaction rail back iron
%   rail_caluminum : Stationary aluminum reaction rail
%   rail_air       : External air below the reaction rail
%
% The historical face name 'rail_caluminum' is preserved
% for compatibility with existing EMDLAB examples.
%
% Usage:
%   emdlab_g2d_lib_lm1
%       Generate and visualize the default geometry.
%
%   emdlab_g2d_lib_lm1(g,...)
%       Generate geometry in the supplied geometry database.
%
%   m = emdlab_g2d_lib_lm1(g,...)
%       Generate geometry and triangular mesh.
%
%   [m,info] = emdlab_g2d_lib_lm1(g,...)
%       Generate geometry, triangular mesh and geometry information.
%
% The template does not assign materials, electrical circuits,
% winding currents or boundary conditions.
%
% To complete the mesh with a multi-layer linear air gap:
%   m.aux_addLineAirGap('ag',0,0,1,0,gap,2);

function [m,info] = emdlab_g2d_lib_lm1(g,p,q,Nwl,shp,ws,wt,ds,dymc,Lemc,mcta,dar,dyrc,gap,xL,Ley)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;

    % winding parameters
    p = 4;
    q = 2;
    Nwl = 1;
    shp = 1;

    % moving primary dimensions
    ws = 10;
    wt = 8;
    ds = 40;
    dymc = 18;
    Lemc = 30;
    mcta = 15;

    % stationary reaction rail dimensions
    dar = 4;
    dyrc = 8;

    % mechanical air gap
    gap = 10;

    % external air domain dimensions
    xL = 1.5;
    Ley = 30;

end

% check number of input arguments
if ~debugMode && nargin ~= 16
    error('Invalid number of input arguments.');
end

% check geometry database
validateattributes(g,{'emdlab_g2d_db'},{'scalar'},mfilename,'g');

% check winding parameters
count = {'real','scalar','finite','positive','integer'};

validateattributes(p,{'double'},count,mfilename,'p');
validateattributes(q,{'double'},count,mfilename,'q');

validateattributes(Nwl,{'double'}, ...
    [count,{'<=',2}],mfilename,'Nwl');

% check coil pitch shortening for double-layer winding
if Nwl == 2

    validateattributes(shp,{'double'}, ...
        {'real','scalar','finite','integer','nonnegative','<',3*q}, ...
        mfilename,'shp');

end

% check geometry dimensions
values = {ws,wt,ds,dymc,dar,dyrc,gap,Ley};
labels = {'ws','wt','ds','dymc','dar','dyrc','gap','Ley'};

for i = 1:numel(values)

    validateattributes(values{i},{'double'}, ...
        {'real','scalar','finite','positive'}, ...
        mfilename,labels{i});

end

% check additional moving-core length
validateattributes(Lemc,{'double'}, ...
    {'real','scalar','finite','nonnegative'},mfilename,'Lemc');

% check moving-core end-face angle
validateattributes(mcta,{'double'}, ...
    {'real','scalar','finite','>',-90,'<',90},mfilename,'mcta');

% check external domain length ratio
validateattributes(xL,{'double'}, ...
    {'real','scalar','finite','>',1},mfilename,'xL');

% calculate slot pitch
tauS = ws+wt;

% calculate pole pitch
tauP = 3*q*tauS;

% calculate number of active slots
activeSlots = 3*q*p;

% calculate additional slots for double-layer winding
extraSlots = 0;

if Nwl == 2

    extraSlots = 3*q-shp;

end

% calculate total number of slots
Ns = activeSlots+extraSlots;

% calculate half-length of the slotted region
halfSlots = Ns*tauS/2;

% calculate total height of the moving primary
H = ds+dymc;

% calculate half-length of the primary at the air-gap surface
xFoot = halfSlots+Lemc;

% calculate half-length of the primary at the upper surface
xTop = xFoot+H*tand(mcta);

% calculate half-length of the external air domain
X = xL*max(xFoot,xTop);

% calculate vertical position of the moving primary
yGap = gap/2;
yTop = yGap+H;

% calculate upper boundary of the external air domain
yBox = yTop+Ley;

% calculate vertical positions of the stationary rail interfaces
% from bottom to top
railY = -yGap-[dar+dyrc+Ley, dar+dyrc, dar, 0];

% calculate minimum iron thickness at the end slots
% the minimum clearance occurs at one of the slot endpoints
endIron = wt/2+Lemc+min(0,ds*tand(mcta));

% geometry database tolerance
tol = g.gtol;

% check unfeasible geometries
if any(~isfinite([Ns,tauP,X,xTop,yBox,railY])) || ...
        min([ws,wt,ds/Nwl,dymc,dar,dyrc,gap,Ley, ...
        xTop,endIron,X-max(xTop,xFoot)]) <= tol

    error('EMDLAB:lm1:Dimensions', ...
        ['Invalid geometry dimensions or clearances. ', ...
        'Check mcta, Lemc, xL and layer thicknesses.']);

end

% calculate horizontal positions of the slot centers
slotCenter = ((1:Ns)-(Ns+1)/2)*tauS;

% define coil face names
coilNames = cell(Nwl,Ns);

for k = 1:Ns

    if Nwl == 1

        coilNames{1,k} = sprintf('ca_%d',k);

    else

        coilNames{1,k} = sprintf('ca_1_%d',k);
        coilNames{2,k} = sprintf('ca_2_%d',k);

    end

end

% define stationary reaction rail face names
railNames = {'rail_air','rail_core','rail_caluminum'};

% collect all geometry face names
faceNames = [coilNames(:).', ...
    {'moving_air','moving_core'},railNames];

% check existing geometry face names
if ~isempty(g.faces) && ...
        any(ismember(faceNames,{g.faces.name}))

    error('EMDLAB:lm1:FaceName', ...
        'One or more LM1 face names are already in use.');

end

%% Moving primary geometry

% store the initial number of edges
% used for assigning mesh settings only to newly created edges
startEdge = g.Nedges;

% add moving-core corner points
leftFoot  = g.addPoint(-xFoot,yGap);
rightFoot = g.addPoint(xFoot,yGap);

leftTop   = g.addPoint(-xTop,yTop);
rightTop  = g.addPoint(xTop,yTop);

% initialize the moving-core boundary
previous = leftFoot;

% initialize moving-core boundary paths
corePath = cell(1,Ns);

% initialize edges located on the air-gap surface
gapEdges = zeros(1,2*Ns+3);

% calculate vertical positions of winding layer interfaces
y = yGap+(0:Nwl)*(ds/Nwl);

% define winding layer colors
coilRGB = [242 143 55;
           238 186 79];

% generate stator slots and winding layers
for k = 1:Ns

    % calculate horizontal positions of the slot boundaries
    xl = slotCenter(k)-ws/2;
    xr = slotCenter(k)+ws/2;

    % initialize slot points and horizontal edges
    L = zeros(1,Nwl+1);
    R = zeros(1,Nwl+1);

    crossEdge = zeros(1,Nwl+1);

    % add slot points and horizontal edges
    for j = 1:Nwl+1

        L(j) = g.addPoint(xl,y(j));
        R(j) = g.addPoint(xr,y(j));

        crossEdge(j) = g.addSegment(L(j),R(j));

    end

    % initialize vertical slot edges
    upL = zeros(1,Nwl);
    upR = zeros(1,Nwl);

    % generate winding layer faces
    for j = 1:Nwl

        % add vertical slot edges
        upL(j) = g.addSegment(L(j),L(j+1));
        upR(j) = g.addSegment(R(j),R(j+1));

        % add closed loop (counterclockwise orientation)
        loop = g.addLoop( ...
            crossEdge(j), ...
            upR(j), ...
            -crossEdge(j+1), ...
            -upL(j));

        % add coil face
        g.addFace(coilNames{j,k},loop);

        % set coil face color
        g.setFaceColor(coilNames{j,k}, ...
            coilRGB(j,1), ...
            coilRGB(j,2), ...
            coilRGB(j,3));

    end

    % add tooth edge on the air-gap surface
    tooth = g.addSegment(previous,L(1));

    % store edges located on the air-gap surface
    gapEdges(2*k-1:2*k) = [tooth,crossEdge(1)];

    % store the moving-core boundary around the slot
    corePath{k} = [tooth,upL,crossEdge(end),-fliplr(upR)];

    % update the previous boundary point
    previous = R(1);

end

% add remaining moving-core boundary edges
lastTooth = g.addSegment(previous,rightFoot);
rightEnd  = g.addSegment(rightFoot,rightTop);
back      = g.addSegment(rightTop,leftTop);
leftEnd   = g.addSegment(leftTop,leftFoot);

% add moving-core closed loop
% counterclockwise orientation
coreLoop = g.addLoop( ...
    [corePath{:}], ...
    lastTooth, ...
    rightEnd, ...
    back, ...
    leftEnd);

%% External air domain around the moving primary

% add external air domain corner points
bl = g.addPoint(-X,yGap);
br = g.addPoint(X,yGap);
tr = g.addPoint(X,yBox);
tl = g.addPoint(-X,yBox);

% add external air domain boundary edges
rightPad = g.addSegment(rightFoot,br);
boxRight = g.addSegment(br,tr);
boxTop   = g.addSegment(tr,tl);
boxLeft  = g.addSegment(tl,bl);
leftPad  = g.addSegment(bl,leftFoot);

% store remaining edges located on the air-gap surface
gapEdges(end-2:end) = [lastTooth,leftPad,rightPad];

% add external air domain closed loop
% counterclockwise orientation
airLoop = g.addLoop( ...
    rightPad, ...
    boxRight, ...
    boxTop, ...
    boxLeft, ...
    leftPad, ...
    -leftEnd, ...
    -back, ...
    -rightEnd);

% add moving primary faces
g.addFace('moving_air',airLoop);
g.addFace('moving_core',coreLoop);

% set moving primary face colors
g.setFaceColor('moving_air',170,235,250);
g.setFaceColor('moving_core',185,195,205);

%% Stationary reaction rail geometry

% initialize stationary rail points and horizontal edges
railL = zeros(1,4);
railR = zeros(1,4);
across = zeros(1,4);

% add stationary rail points and horizontal edges
for j = 1:4

    railL(j) = g.addPoint(-X,railY(j));
    railR(j) = g.addPoint(X,railY(j));

    across(j) = g.addSegment(railL(j),railR(j));

end

% define stationary rail face colors
railRGB = [170 235 250;
           185 195 205;
            37 177  76];

% generate stationary rail faces from bottom to top
for j = 1:3

    % add vertical boundary edges
    eR = g.addSegment(railR(j),railR(j+1));
    eL = g.addSegment(railL(j),railL(j+1));

    % add closed loop (counterclockwise orientation)
    loop = g.addLoop( ...
        across(j), ...
        eR, ...
        -across(j+1), ...
        -eL);

    % add stationary rail face
    g.addFace(railNames{j},loop);

    % set stationary rail face color
    g.setFaceColor(railNames{j}, ...
        railRGB(j,1), ...
        railRGB(j,2), ...
        railRGB(j,3));

end

%% Optional triangular mesh generation

if nargout > 0

    % get IDs of newly created geometry edges
    newIDs = [g.edges(startEdge+1:end).id];

    % calculate nominal mesh size
    hCore = min([ ...
        ds/(3*Nwl), ...
        ws/2, ...
        wt/2, ...
        dymc/2, ...
        dyrc/2]);

    % calculate mesh size near the air gap and aluminum rail
    hGap = min([hCore,gap/2,dar/2]);

    % assign nominal mesh size to newly created edges
    g.setEdgeMeshMaxLength(newIDs,hCore);

    % assign finer mesh size near the air-gap surfaces
    % and along the aluminum reaction rail boundaries
    g.setEdgeMeshMaxLength( ...
        [gapEdges,across(3:4),eL,eR],hGap);

    % generate triangular mesh
    m = g.generateMesh('mg0');

end

%% Optional geometry and winding information

if nargout > 1

    % number of slots
    info.Ns = Ns;
    info.activeSlots = activeSlots;
    info.extraSlots = extraSlots;

    % slot pitch and pole pitch
    info.slotPitch = tauS;
    info.polePitch = tauP;

    % slot center positions
    info.slotCenterX = slotCenter;

    % winding layer center positions
    info.layerCenterY = (y(1:end-1)+y(2:end))/2;

    % coil face names
    info.coilNames = coilNames;

    % mechanical air-gap length
    info.gap = gap;

    % external domain limits
    info.xLimits = [-X X];
    info.yLimits = [railY(1) yBox];

    % moving primary lengths
    info.primaryLengthAtGap = 2*xFoot;
    info.primaryLengthAtTop = 2*xTop;

end

%% Visualize geometry in debug mode

if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end