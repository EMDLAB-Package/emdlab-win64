clc;
clear;
close all;
addpath(genpath('C:\emdlab-win64'));

%% EMDLAB | 60-slot, 10-pole outer-rotor SynRM
% Nonlinear 2-D magnetostatic snapshot. Keep the supplied synrm2 file
% beside this script. Dimensions are in mm and phase currents in A.
addpath(fileparts(mfilename('fullpath')));

%% Preliminary dimensions and operating point
gv_ISD = 120;                  % Stationary support bore
gv_OSD = 200;                  % Stator tooth-tip diameter
gv_g = 0.8;                    % Radial air gap
gv_IRD = gv_OSD+2*gv_g;        % Rotor bore diameter
gv_ORD = 260;                  % Rotor outside diameter
gv_Lstk = 100;
gv_Ns = 60;
gv_p = 10;                     % Total poles
gv_wst = 5.2;                  % Constant tooth width
gv_dss = 23;                   % Leaves 17 mm stator back iron
gv_bs0 = 2.8;
gv_hs0 = 0.8;
gv_tta = 25;                   % Degrees
gv_Nfb = 4;
gv_Kair = 0.40;                % Air fraction on the rotor q-axis
gv_wry = 1.1*ones(gv_Nfb,1)';           % Increase the outermost iron thickness
gv_db = 0.9*ones(gv_Nfb-1,1)';             % Barrier ratios from bore to outside
gv_wtrib = 1.0;                % Bore-side tangential rib
gv_Ntc = 20;                   % Series turns per full-pitch coil
gv_kfill = 0.42;               % Net copper area / winding region area
gv_Iph = 7.5;                  % RMS phase current, assumed test point
gv_delta = 45;                 % Electrical degrees, MMF ahead of rotor d-axis
meshScale = 2;                 % Reduce to 0.7 for a finer mesh

pp = gv_p/2;
q = gv_Ns/(3*gv_p);
pitch = gv_Ns/gv_p;
Rs = gv_OSD/2;
Rr = gv_IRD/2;
assert(q==2 && pp==5 && pitch==6,'Winding requires 60 slots and 10 poles.');
assert(Rs-gv_dss>gv_ISD/2 && Rr>Rs && gv_ORD/2>Rr);
assert(numel(gv_wry)==gv_Nfb && numel(gv_db)==gv_Nfb-1);

%% Single-layer distributed winding with one series path per phase
% Each 12-slot repeat is A- A- C+ C+ B- B- A+ A+ C- C- B+ B+.
% Return conductors are six slots away. Slot 1 is on the positive x-axis.
offset = (0:pp-1)'*(2*pitch);
pA = reshape(([1 2 7 8]+offset).',1,[]);
pB = pA+4;
pC = pA+2;
ntc = gv_Ntc*repmat([-1 -1 1 1],1,pp);
assert(isequal(sort([pA pB pC]),1:gv_Ns) && sum(ntc)==0);
W = zeros(3,gv_Ns);
W(1,pA) = ntc;
W(2,pB) = ntc;
W(3,pC) = -ntc;
thetaSlot = (0:gv_Ns-1)'*2*pi/gv_Ns;
F = W*exp(1i*pp*thetaSlot);
kw = abs(F)./sum(abs(W),2);
assert(max(abs(kw-cosd(15)))<1e-10);
assert(max(abs(F/F(1)-exp(1i*2*pi*(0:2)'/3)))<1e-10);
Iabc = sqrt(2)*gv_Iph*[1 -0.5 -0.5];
% Negative A belt is centered at +3 mechanical degrees. The fundamental
% MMF axis lies another 90 electrical degrees ahead. The synrm2 q-axis
% starts at zero and the adjacent d-axis is pi/gv_p away.
thetaBelt = (q-1)*pi/gv_Ns;
thetaMMF = thetaBelt+pi/gv_p;
thetaRotor = thetaMMF-pi/gv_p-deg2rad(gv_delta)/pp;

%% One half-slot and one half-pole
g = emdlab_g2d_db;
emdlab_g2d_lib_tc4(g,gv_ISD,gv_OSD,gv_Ns,gv_wst,gv_dss, ...
    gv_bs0,gv_hs0,gv_tta,'stator','sc','sap');
emdlab_g2d_lib_rm_synrm2(g,gv_IRD,gv_ORD,gv_p,gv_Kair, ...
    gv_wry,gv_db,gv_wtrib,'rotor','fb');

% Resolve the tooth tips, bore rib and narrow rotor webs.
rMesh = [gv_ISD/2 Rs-gv_dss Rs-3 Rs Rr Rr+gv_wtrib Rr+6 gv_ORD/2];
hMesh = meshScale*[2.0 0.8 0.6 0.32 0.32 0.32 0.55 0.8];
f_mesh = @(r) interp1(rMesh,hMesh,r,'linear','extrap');
g.setMeshLengthByRadialFunction(f_mesh);
m = g.generateMesh('mg0');
m.addMaterial('m330',emdlab_mlib_es_M330_35A);
m.addMaterial('copper',emdlab_mlib_copper);
m.setMaterial('stator','m330');
m.setMaterial('rotor','m330');
m.setMaterial('sc','copper');

%% Assemble the complete cross-section
m.aux_cmxjcrj('stator',gv_Ns);
m.aux_cmxjcrj('sap',gv_Ns);
m.aux_cmxjcr('sc',gv_Ns);
m.aux_cmxjcrj('rotor',gv_p);
if gv_Nfb>1
    m.aux_unify('fb');
else
    m.changeMeshZoneName('fb1','fb');
end
m.aux_cmxjcrj('fb',gv_p);
m.rotateMeshZone('rotor',thetaRotor);
m.rotateMeshZone('fb',thetaRotor);
m.aux_addCircularAirGap('ag',0,0,Rs,0,0,Rr,ceil(3/meshScale));

%% Copper loading from the actual mesh area of a complete slot
A_slot = m.mzs.sc1.getArea;
A_wire = gv_kfill*A_slot/gv_Ntc;
Jrms = gv_Iph/A_wire;
fprintf('q = %d, kw1 = %.5f, series turns/phase = %d\n',q,kw(1),sum(ntc>0)*gv_Ntc);
fprintf('Slot area = %.3f mm^2, copper per turn = %.3f mm^2\n',A_slot,A_wire);
fprintf('RMS copper current density = %.3f A/mm^2\n',Jrms);
fprintf('Rotor rotation = %.3f mechanical deg\n',rad2deg(thetaRotor));

%% Nonlinear magnetostatic solution
s = emdlab_solvers_ms2d_tl3_ihnl(m);
s.setLengthUnit('mm');
s.setDepth(gv_Lstk);
s.defineCoil('phaseA');
s.defineCoil('phaseB');
s.defineCoil('phaseC');
s.addMeshZones2Coil('phaseA',"sc"+string(pA),ntc,gv_kfill);
s.addMeshZones2Coil('phaseB',"sc"+string(pB),ntc,gv_kfill);
s.addMeshZones2Coil('phaseC',"sc"+string(pC),-ntc,gv_kfill);
s.setCoilCurrent('phaseA',Iabc(1));
s.setCoilCurrent('phaseB',Iabc(2));
s.setCoilCurrent('phaseC',Iabc(3));

% Impose Az = 0 at the stator bore and rotor OD. Check sector joins first.
bn = m.getfbn;
rb = hypot(m.nodes(bn,1),m.nodes(bn,2));
assert(all(min(abs(rb-gv_ISD/2),abs(rb-gv_ORD/2))<1e-5), ...
    'Unexpected free boundary inside the motor. Inspect the mesh joins.');
s.setAzBC(bn,0);
s.solve(150);
lambdaABC = [s.evalCoilFluxLinkage('phaseA'),s.evalCoilFluxLinkage('phaseB'), ...
    s.evalCoilFluxLinkage('phaseC')];
fprintf('Phase flux linkages [Wb turn] = %.6g, %.6g, %.6g\n',lambdaABC);
m.showg;
s.plotBmagF(18,'rotor','stator');
clim([0 1.8]);
s.plotBrBtOnCircle(0,0,(Rs+Rr)/2,1800);
