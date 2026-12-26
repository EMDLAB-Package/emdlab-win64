clc;
clear;
close all;
addpath(genpath('C:\emdlab-win64'));
addpath(fileparts(mfilename('fullpath')));

%% EMDLAB | Primary field of a single-sided linear induction motor
% Left and right boundaries repeat the full enclosure, including end air.
% Keep the included emdlab_mcs_lineAirGap.m beside this script.
% Nonlinear magnetostatic snapshot of a balanced three-phase winding.
% LM1 calls the wound primary moving_core. The rail carries no imposed
% current. This static calculation excludes induced currents and slip.

%% LM1 dimensions in mm
gv_p = 4;
gv_q = 2;
gv_Nwl = 1;                   % 1 = single layer, 2 = double layer
gv_shp = 1;                   % Coil shortening in slots, double layer only
gv_ws = 10;
gv_wt = 8;
gv_ds = 40;
gv_dymc = 18;
gv_Lemc = 30;
gv_mcta = 15;                 % Degrees from vertical
gv_dar = 4;
gv_dyrc = 8;
gv_g = 10;
gv_xL = 1.5;
gv_Ley = 30;
gv_Lstk = 100;                % Assumed out-of-plane width
gv_Ntc = 85;                  % Turns per coil
gv_Iph = 1.9;                 % RMS phase current in A
gv_alpha = 0;                 % Electrical phase angle in degrees
gv_kfill = 0.42;              % Assumed net copper fraction
gv_Nlayers = 5;              % Number of triangle strips across the gap
meshScale = 1;                % Reduce for a mesh sensitivity check
openGUI = true;
assert(mod(gv_p,2)==0,'The winding uses complete pairs of poles.');
assert(gv_Ntc>0 && mod(gv_Ntc,1)==0 && gv_Iph>=0 && gv_Lstk>0);
assert(gv_kfill>0 && gv_kfill<=1 && meshScale>0);

%% Full primary, rail and exterior air
g = emdlab_g2d_db;
emdlab_g2d_lib_lm1(g,gv_p,gv_q,gv_Nwl,gv_shp,gv_ws,gv_wt,gv_ds, ...
    gv_dymc,gv_Lemc,gv_mcta,gv_dar,gv_dyrc,gv_g,gv_xL,gv_Ley);
gv_taus = gv_ws+gv_wt;
gv_taup = 3*gv_q*gv_taus;
Nactive = 3*gv_q*gv_p;
coilPitch = 3*gv_q;
gv_Ns = Nactive;
if gv_Nwl==2
    coilPitch = coilPitch-gv_shp;
    gv_Ns = Nactive+coilPitch;
end
assert(g.Nfaces==gv_Ns*gv_Nwl+5,'Check the LM1 version and slot count.');
slotX = ((1:gv_Ns)-(gv_Ns+1)/2)*gv_taus;

%% Grade the mesh by height and add the horizontal gap exactly once
yg = gv_g/2;
yr = -yg-gv_dar-gv_dyrc;
yt = yg+gv_ds+gv_dymc;
yMesh = [yr-gv_Ley yr -yg-gv_dar -yg yg yg+gv_ds yt yt+gv_Ley];
hGap = min([gv_g/5 gv_dar/2 gv_ws/4 gv_wt/4]);
hSlot = min([gv_ws/3 gv_wt/3 gv_ds/(3*gv_Nwl)]);
hMesh = meshScale*[6 min(3,gv_dyrc/3) hGap hGap hGap hSlot min(4,gv_dymc/3) 6];
f_mesh = @(y) interp1(yMesh,hMesh,y,'linear','extrap');
g.setMeshLengthByYFunction(f_mesh);

% Match the two enclosure sides even if the corresponding edges have
% opposite directions. A graded edge can otherwise give unequal y nodes.
X = gv_xL*(gv_Ns*gv_taus/2+gv_Lemc+max(0,(gv_ds+gv_dymc)*tand(gv_mcta)));
tolBC = 1e-5;
for j = 1:g.Nedges
    edge = g.edges(j).ptr;
    if abs(edge.p0.x-edge.p1.x)<tolBC && abs(abs(edge.p0.x)-X)<tolBC
        dy = abs(edge.p1.y-edge.p0.y);
        he = min(f_mesh([edge.p0.y edge.p1.y]));
        edge.setNnodes(max(3,ceil(dy/he)+1));
    end
end
m = g.generateMesh('mg0');
m.addMaterial('m530',emdlab_mlib_es_M530_50A);
m.addMaterial('copper',emdlab_mlib_copper);
m.addMaterial('aluminium',emdlab_mlib_aluminium);
m.setMaterial('moving_core','m530');
m.setMaterial('rail_core','m530');
m.setMaterial('rail_caluminum','aluminium');
ag = m.aux_addLineAirGap('ag',0,0,1,0,gv_g,gv_Nlayers);
assert(isprop(ag,'Nlayers') && ag.Nlayers==gv_Nlayers, ...
    'Load the supplied lineAirGap class. Check which emdlab_mcs_lineAirGap -all.');
expectedY = linspace(-yg,yg,gv_Nlayers+1).';
rowY = uniquetol(ag.m.nodes(:,2),tolBC,'DataScale',1);
assert(numel(rowY)==numel(expectedY) && max(abs(rowY(:)-expectedY))<tolBC);
fprintf('Air gap: %d strips, %.5g mm per strip.\n',gv_Nlayers,gv_g/gv_Nlayers);

%% Signed phase map, ordered from left to right
% Absolute codes 1, 2, 3 identify phases A, B, C. Sign gives +/- z.
% Six phase belts per pole pair: A-, C+, B-, A+, C-, B+.
belt = repelem([-1 3 -2 1 -3 2],gv_q);
codes = zeros(gv_Nwl,gv_Ns);
codes(1,1:Nactive) = repmat(belt,1,gv_p/2);
if gv_Nwl==2
    % Each layer-1 side returns in layer 2, displaced by the coil pitch.
    % Unoccupied half-slots at both ends remain air.
    codes(2,coilPitch+(1:Nactive)) = -codes(1,1:Nactive);
end
phaseNames = {'phaseA','phaseB','phaseC'};
phaseRGB = [222 99 53;39 122 182;32 151 112];
zone = strings(size(codes));
for layer = 1:gv_Nwl
    for k = 1:gv_Ns
        if gv_Nwl==1
            id = sprintf('ca_%d',k);
        else
            id = sprintf('ca_%d_%d',layer,k);
        end
        zone(layer,k) = string(id);
        ph = abs(codes(layer,k));
        if ph==0
            m.setMeshZoneColor(id,180,231,247);
        else
            m.setMaterial(id,'copper');
            m.setMeshZoneColor(id,phaseRGB(ph,:));
        end
    end
end

%% Nonlinear magnetostatic solver and primary winding
s = emdlab_solvers_ms2d_tl3_ihnl(m);
s.setLengthUnit('mm');
s.setDepth(gv_Lstk);
Iabc = sqrt(2)*gv_Iph*cosd(gv_alpha+[0 -120 120]);
W = zeros(3,gv_Ns);
for ph = 1:3
    mask = abs(codes)==ph;
    turns = gv_Ntc*sign(codes(mask));
    assert(sum(turns)==0 && nnz(mask)==gv_Nwl*Nactive/3);
    W(ph,:) = gv_Ntc*sum(sign(codes).*mask,1);
    s.defineCoil(phaseNames{ph});
    s.addMeshZones2Coil(phaseNames{ph},zone(mask),turns,gv_kfill);
    s.setCoilCurrent(phaseNames{ph},Iabc(ph));
end
% Verify the winding fundamental using the actual longitudinal positions.
F = W*exp(1i*pi*slotX(:)/gv_taup);
kw1 = abs(F)/(gv_Ntc*gv_Nwl*Nactive/3);
assert(max(abs(F/F(1)-exp(1i*2*pi*(0:2)'/3)))<1e-8);
assert(abs(sum(Iabc))<1e-10*max(1,gv_Iph));

%% Even master/slave conditions across the full enclosure
% The top and bottom have Az = 0, including all four corners.
% A left-side master and its right-side slave must have identical y.
% The translation is the full box width, not the winding or pole pitch.
bn = m.getfbn;
bn = bn(:);
xy = m.nodes(bn,:);
fixed = abs(xy(:,2)-yMesh(1))<tolBC | abs(xy(:,2)-yMesh(end))<tolBC;
k0 = bn(fixed);
km = bn(~fixed & abs(xy(:,1)+X)<tolBC);
ks = bn(~fixed & abs(xy(:,1)-X)<tolBC);
assert(~isempty(km) && numel(km)==numel(ks) && ...
    numel(k0)+numel(km)+numel(ks)==numel(bn), ...
    'Unpaired side nodes or unexpected internal free edges.');
[~,im] = sort(m.nodes(km,2));
[~,iSlave] = sort(m.nodes(ks,2));
km = km(im);
ks = ks(iSlave);
shiftError = m.nodes(ks,:)-m.nodes(km,:)-[2*X 0];
assert(max(abs(shiftError(:)))<tolBC,'The left and right meshes must match.');
assert(nnz(abs(m.nodes(km,2))<=yg+tolBC)==gv_Nlayers+1, ...
    'Check the master/slave nodes at the gap.');
s.setAzBC(k0,0);
s.setEvenPeriodicBC(km,ks);
s.solve;
Az = s.results.A;
periodicError = max(abs(Az(km)-Az(ks)));
fprintf('%d master/slave pairs. Maximum Az mismatch = %.3g Wb/m.\n',numel(km),periodicError);
assert(periodicError<=1e-10+1e-7*max(abs(Az(:))),'Periodic solution mismatch.');

%% Phase flux linkages and centerline magnetic flux density
lambdaABC = [s.evalCoilFluxLinkage('phaseA'),s.evalCoilFluxLinkage('phaseB'), ...
    s.evalCoilFluxLinkage('phaseC')];
x = linspace(-X+0.01,X-0.01,4001);
[Bx,By] = s.getBxByOnPoints(x,zeros(size(x)),true);
Bx = reshape(Bx,1,[]);
By = reshape(By,1,[]);
assert(all(isfinite([Bx By lambdaABC])),'Invalid field sample or linkage.');
gapField = table(x(:),Bx(:),By(:),hypot(Bx(:),By(:)), ...
    'VariableNames',{'x_mm','Bx_T','By_T','Bmag_T'});
% Fourier projection over a centered window spanning complete pole pairs.
L = gv_p*gv_taup;
xx = linspace(-L/2,L/2,gv_p*432+1);
yy = interp1(x,By,xx,'linear');
By1_peak = (2/L)*abs(trapz(xx,yy.*exp(-1i*pi*xx/gv_taup)));
fprintf('Slots = %d, pole pitch = %.3f mm, winding factor = %.5f\n',gv_Ns,gv_taup,kw1(1));
fprintf('Phase currents [A] = %.6f, %.6f, %.6f\n',Iabc);
fprintf('Flux linkages [Wb turn] = %.6g, %.6g, %.6g\n',lambdaABC);
fprintf('Normal air-gap fundamental, peak = %.5f T\n',By1_peak);
% writetable(gapField,'LM1_gap_field.csv');

%% Plots and interactive field viewer
m.showmzs;
figure('Color','w','Name','Air-gap strips');
triplot(ag.m.cl,ag.m.nodes(:,1),ag.m.nodes(:,2),'Color',[0.1 0.35 0.55]);
axis equal; xlim([-2 2]*gv_taus); ylim([-1.2 1.2]*yg);
xlabel('x (mm)'); ylabel('y (mm)');
title(sprintf('%d air-gap layers, %.3g mm each',gv_Nlayers,gv_g/gv_Nlayers));
s.plotBmagF(22,'moving_core','rail_core');
figure('Color','w','Name','LM1 air-gap field');
plot(x,1e3*By,'LineWidth',1.4);
hold on;
plot(x,1e3*Bx,'LineWidth',1.1);
grid on; box on;
xlabel('Longitudinal position x (mm)');
ylabel('Flux density (mT)');
legend('Normal B_y','Tangential B_x','Location','best');
title(sprintf('Primary field at y = 0 mm, current angle = %.1f deg',gv_alpha));
if openGUI
    s.gui;
end
