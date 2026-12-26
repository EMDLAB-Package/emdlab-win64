function [m,info] = emdlab_g2d_lib_lm1(g,p,q,Nwl,shp,ws,wt,ds,dymc,Lemc,mcta,dar,dyrc,gap,xL,Ley)
% EMDLAB | Single-sided linear induction motor, 2-D geometry
% Build a slotted moving primary and a stationary aluminum reaction rail
% with iron backing. The x-axis follows the direction of travel. The
% midline of the air gap is y = 0. All dimensions are in mm.
%
% Run without inputs to display the original single-layer example.
% With inputs, the supplied geometry database is modified in place.
%   emdlab_g2d_lib_lm1(...)            Geometry only
%   m = emdlab_g2d_lib_lm1(...)        Also generate the mg0 mesh
%   [m,info] = emdlab_g2d_lib_lm1(...) Also return dimensions and slot names
%
% g        EMDLAB geometry database
% p        Number of poles
% q        Slots per pole per phase for the three-phase winding
% Nwl      Number of winding layers, 1 or 2
% shp      Shortening in whole slot pitches for two layers, 0 to 3*q-1
%          Ignored for a single layer
% ws, wt   Slot width and tooth width
% ds       Total slot depth, shared equally by both layers if Nwl = 2
% dymc     Moving-core yoke thickness
% Lemc     Additional iron at each end, measured on the gap side
% mcta     End-face angle from vertical in degrees, positive widens the top
% dar      Aluminum sheet thickness
% dyrc     Rail back-iron thickness
% gap      Clear mechanical air gap
% xL       Domain length divided by maximum primary length (greater than 1)
% Ley      Air padding above the primary and below the rail
%
% Slot indexing runs from left to right. Layer 1 is closest to the gap.
% Coil faces are ca_i or ca_1_i and ca_2_i. End slots are retained even
% if a later winding assignment leaves a coil side unoccupied.
% The historical zone name rail_caluminum is preserved for compatibility.
% The template does not assign materials, circuits or boundary conditions.
% For a complete static mesh call m.aux_addLineAirGap('ag',0,0,1,0,gap,2)
% once on the returned mesh before constructing the field solver.

debugMode = nargin==0;
if debugMode
    g = emdlab_g2d_db;
    p = 4;
    q = 2;
    Nwl = 1;
    shp = 1;
    ws = 10;
    wt = 8;
    ds = 40;
    dymc = 18;
    Lemc = 30;
    mcta = 15;
    dar = 4;
    dyrc = 8;
    gap = 10;
    xL = 1.5;
    Ley = 30;
else
    narginchk(16,16);
end

%% Validate the complete design before creating edges
validateattributes(g,{'emdlab_g2d_db'},{'scalar'},mfilename,'g');
count = {'real','scalar','finite','positive','integer'};
validateattributes(p,{'double'},count,mfilename,'p');
validateattributes(q,{'double'},count,mfilename,'q');
validateattributes(Nwl,{'double'},[count,{'<=',2}],mfilename,'Nwl');
if Nwl==2
    validateattributes(shp,{'double'},{'real','scalar','finite','integer', ...
        'nonnegative','<',3*q},mfilename,'shp');
end
values = {ws,wt,ds,dymc,dar,dyrc,gap,Ley};
labels = {'ws','wt','ds','dymc','dar','dyrc','gap','Ley'};
for i = 1:numel(values)
    validateattributes(values{i},{'double'},{'real','scalar','finite','positive'}, ...
        mfilename,labels{i});
end
validateattributes(Lemc,{'double'},{'real','scalar','finite','nonnegative'},mfilename,'Lemc');
validateattributes(mcta,{'double'},{'real','scalar','finite','>',-90,'<',90},mfilename,'mcta');
validateattributes(xL,{'double'},{'real','scalar','finite','>',1},mfilename,'xL');

%% Primary and rail dimensions
tauS = ws+wt;
tauP = 3*q*tauS;
activeSlots = 3*q*p;
extraSlots = 0;
if Nwl==2
    extraSlots = 3*q-shp;
end
Ns = activeSlots+extraSlots;
halfSlots = Ns*tauS/2;
H = ds+dymc;
xFoot = halfSlots+Lemc;
xTop = xFoot+H*tand(mcta);
X = xL*max(xFoot,xTop);
yGap = gap/2;
yTop = yGap+H;
yBox = yTop+Ley;
railY = -yGap-[dar+dyrc+Ley, dar+dyrc, dar, 0];
% The smallest clearance to an end slot occurs at one of its two ends.
endIron = wt/2+Lemc+min(0,ds*tand(mcta));
tol = g.gtol;
if any(~isfinite([Ns,tauP,X,xTop,yBox,railY])) || ...
        min([ws,wt,ds/Nwl,dymc,dar,dyrc,gap,Ley,xTop,endIron,X-max(xTop,xFoot)])<=tol
    error('EMDLAB:lm1:Dimensions','Invalid clearance. Check mcta, Lemc, xL and the layer thicknesses.');
end
slotCenter = ((1:Ns)-(Ns+1)/2)*tauS;
coilNames = cell(Nwl,Ns);
for k = 1:Ns
    if Nwl==1
        coilNames{1,k} = sprintf('ca_%d',k);
    else
        coilNames{1,k} = sprintf('ca_1_%d',k);
        coilNames{2,k} = sprintf('ca_2_%d',k);
    end
end
railNames = {'rail_air','rail_core','rail_caluminum'};
faceNames = [coilNames(:).',{'moving_air','moving_core'},railNames];
if ~isempty(g.faces) && any(ismember(faceNames,{g.faces.name}))
    error('EMDLAB:lm1:FaceName','One or more LM1 face names are already in use.');
end

%% Moving core and slots
% Share every interface edge. A negative edge ID reverses its direction.
% Both winding layouts use the same path around the iron.
startEdge = g.Nedges;
leftFoot = g.addPoint(-xFoot,yGap);
rightFoot = g.addPoint(xFoot,yGap);
leftTop = g.addPoint(-xTop,yTop);
rightTop = g.addPoint(xTop,yTop);
previous = leftFoot;
corePath = cell(1,Ns);
gapEdges = zeros(1,2*Ns+3);
y = yGap+(0:Nwl)*(ds/Nwl);
coilRGB = [242 143 55; 238 186 79];
for k = 1:Ns
    xl = slotCenter(k)-ws/2;
    xr = slotCenter(k)+ws/2;
    L = zeros(1,Nwl+1);
    R = zeros(1,Nwl+1);
    crossEdge = zeros(1,Nwl+1);
    for j = 1:Nwl+1
        L(j) = g.addPoint(xl,y(j));
        R(j) = g.addPoint(xr,y(j));
        crossEdge(j) = g.addSegment(L(j),R(j));
    end
    upL = zeros(1,Nwl);
    upR = zeros(1,Nwl);
    for j = 1:Nwl
        upL(j) = g.addSegment(L(j),L(j+1));
        upR(j) = g.addSegment(R(j),R(j+1));
        loop = g.addLoop(crossEdge(j),upR(j),-crossEdge(j+1),-upL(j));
        g.addFace(coilNames{j,k},loop);
        g.setFaceColor(coilNames{j,k},coilRGB(j,1),coilRGB(j,2),coilRGB(j,3));
    end
    tooth = g.addSegment(previous,L(1));
    gapEdges(2*k-1:2*k) = [tooth,crossEdge(1)];
    corePath{k} = [tooth,upL,crossEdge(end),-fliplr(upR)];
    previous = R(1);
end
lastTooth = g.addSegment(previous,rightFoot);
rightEnd = g.addSegment(rightFoot,rightTop);
back = g.addSegment(rightTop,leftTop);
leftEnd = g.addSegment(leftTop,leftFoot);
coreLoop = g.addLoop([corePath{:}],lastTooth,rightEnd,back,leftEnd);

%% Exterior air above and beside the primary
bl = g.addPoint(-X,yGap);
br = g.addPoint(X,yGap);
tr = g.addPoint(X,yBox);
tl = g.addPoint(-X,yBox);
rightPad = g.addSegment(rightFoot,br);
boxRight = g.addSegment(br,tr);
boxTop = g.addSegment(tr,tl);
boxLeft = g.addSegment(tl,bl);
leftPad = g.addSegment(bl,leftFoot);
gapEdges(end-2:end) = [lastTooth,leftPad,rightPad];
airLoop = g.addLoop(rightPad,boxRight,boxTop,boxLeft,leftPad,-leftEnd,-back,-rightEnd);
g.addFace('moving_air',airLoop);
g.addFace('moving_core',coreLoop);
g.setFaceColor('moving_air',170,235,250);
g.setFaceColor('moving_core',185,195,205);

%% Rail from bottom to top, with shared horizontal edges
railL = zeros(1,4);
railR = zeros(1,4);
across = zeros(1,4);
for j = 1:4
    railL(j) = g.addPoint(-X,railY(j));
    railR(j) = g.addPoint(X,railY(j));
    across(j) = g.addSegment(railL(j),railR(j));
end
railRGB = [170 235 250;185 195 205;37 177 76];
for j = 1:3
    eR = g.addSegment(railR(j),railR(j+1));
    eL = g.addSegment(railL(j),railL(j+1));
    loop = g.addLoop(across(j),eR,-across(j+1),-eL);
    g.addFace(railNames{j},loop);
    g.setFaceColor(railNames{j},railRGB(j,1),railRGB(j,2),railRGB(j,3));
end

%% Optional mesh and geometry data
% No global graphics reset or remeshing of existing edges in the database.
if nargout>0
    newIDs = [g.edges(startEdge+1:end).id];
    hCore = min([ds/(3*Nwl),ws/2,wt/2,dymc/2,dyrc/2]);
    hGap = min([hCore,gap/2,dar/2]);
    g.setEdgeMeshMaxLength(newIDs,hCore);
    g.setEdgeMeshMaxLength([gapEdges,across(3:4),eL,eR],hGap);
    m = g.generateMesh('mg0');
end
if nargout>1
    info.Ns = Ns;
    info.activeSlots = activeSlots;
    info.extraSlots = extraSlots;
    info.slotPitch = tauS;
    info.polePitch = tauP;
    info.slotCenterX = slotCenter;
    info.layerCenterY = (y(1:end-1)+y(2:end))/2;
    info.coilNames = coilNames;
    info.gap = gap;
    info.xLimits = [-X X];
    info.yLimits = [railY(1) yBox];
    info.primaryLengthAtGap = 2*xFoot;
    info.primaryLengthAtTop = 2*xTop;
end
if debugMode
    g.showSketch;
    g.showFaces;
end
end
