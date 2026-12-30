clc;
clear;
close all;
addpath(genpath('C:\emdlab-win64'));

%% EMDLAB | 36-slot, four-pole inner-rotor PM-assisted SynRM
% Nonlinear magnetostatic solution with stator currents and Y30BH ferrite.
% Keep the supplied rotor template alongside this script.
addpath(fileparts(mfilename('fullpath')));

%% Dimensions in mm, current in RMS amperes
gv_ISD = 75;
gv_OSD = 125;
gv_Lstk = 70;
gv_Ns = 36;
gv_p = 4;
gv_wst = 3;
gv_dss = 15;
gv_bs0 = 2.4;
gv_hs0 = 0.6;
gv_tta = 25;
gv_Dsh = 24;
gv_Ntc = 85;
gv_g = 0.4;
gv_Iph = 1.9;                % Set to zero for the magnet-only solution
gv_kfill = 0.15;             % Retained from the reference winding
gv_theta = pi/gv_p-pi/gv_Ns; % Mechanical rotation of rotor geometry, rad
gv_alpha = 0;                % Electrical current angle, rad
meshScale = 2;               % Reduce to check mesh convergence

%% PM-assisted rotor, with layers ordered from shaft to rim
gv_ORD = gv_ISD-2*gv_g;
gv_Nfb = 3;
gv_Kair = 0.45;
gv_wry = [0.8 0.8 0.8];
gv_dm = [0.8 0.8];
gv_wm = [0.65 0.35 0.35];    % Fractions of the available half-pole span
gv_wrribs = [0.5 0.5 0.5];   % Full radial rib widths, e.g. [1.2 0 0.8]
gv_wtrib = 0.6;
assert(gv_Ns==36 && gv_p==4,'The winding below is for 36 slots and 4 poles.');
assert(numel(gv_wry)==gv_Nfb && numel(gv_dm)==gv_Nfb-1);
assert(gv_Iph>=0 && meshScale>0 && gv_g>0);

%% Y30BH ferrite | approximate normal demagnetization line
% Masetec Ferrite 2020, p. 2, grade Y30BH
% https://www.masetec.com/wp-content/uploads/2025/04/masetec_Ferrite_2020.pdf
% Midpoints of Br = 380-390 mT and HcB magnitude = 223-235 kA/m.
% Fit B_parallel = Br + muPM*H_parallel through the two intercepts.
% This secant model omits the knee, temperature and irreversible losses.
% Replace both intercepts with values from the actual supplier if known.
gv_Br = 0.385;                % T
gv_HcB = -229000;             % A/m, signed normal coercivity, not HcJ
gv_polarity = 1;              % +1 outward at first pole, -1 reverses all
assert(gv_Br>0 && gv_HcB<0 && ismember(gv_polarity,[-1 1]));
muPM = gv_Br/abs(gv_HcB);
ferrite = emdlab_mlib_permanentMagnet;
ferrite.MagneticPermeability.value = muPM;
ferrite.MagneticPermeability.isIsotropic = true;
ferrite.MagneticPermeability.isLinear = true;
ferrite.ElectricConductivity.value = 0;

%% Create stator and rotor sectors
g = emdlab_g2d_db;
emdlab_g2d_lib_tc3(g,gv_ISD,gv_OSD,gv_Ns,gv_wst,gv_dss, ...
    gv_bs0,gv_hs0,gv_tta,'stator','sc','sap');
emdlab_g2d_lib_rm_pmasynrm2(g,gv_Dsh,gv_ORD,gv_p,gv_Kair, ...
    gv_wry,gv_dm,gv_wm,gv_wrribs,gv_wtrib,'rotor','magnet','fb');

%% Mesh refinement around the ribs, air gap and tooth tips
Rr = gv_ORD/2;
Rs = gv_ISD/2;
rMesh = [gv_Dsh/2 Rr-4 Rr-gv_wtrib Rr Rs Rs+2 Rs+gv_dss gv_OSD/2];
hMesh = meshScale*[0.85 0.42 0.20 0.18 0.18 0.35 1.0 1.8];
g.setMeshLengthByRadialFunction(@(r) interp1(rMesh,hMesh,r,'linear','extrap'));
m = g.generateMesh('mg0');
m.addMaterial('m330',emdlab_mlib_es_M330_35A);
m.addMaterial('copper',emdlab_mlib_copper);
m.addMaterial('Y30BH',ferrite);
m.setMaterial('rotor','m330');
m.setMaterial('stator','m330');
m.setMaterial('sc','copper');

%% Full mesh. Air pockets and the air gap retain the default air material.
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
m.rotateMeshZone('rotor',gv_theta);
m.rotateMeshZone('fb',gv_theta);

% Mirror both magnet halves within each pole. Keep different poles and
% layers separate, e.g. pmL2P3 denotes layer 2 in mechanical pole 3.
pmZones = cell(gv_Nfb,gv_p);
for layer = 1:gv_Nfb
    prefix = sprintf('pmL%dP',layer);
    m.changeMeshZoneName(sprintf('magnet%d',layer),prefix);
    m.aux_cmxjcr(prefix,gv_p);
    for pole = 1:gv_p
        zone = sprintf('%s%d',prefix,pole);
        pmZones{layer,pole} = zone;
        m.setMaterial(zone,'Y30BH');
        m.rotateMeshZone(zone,gv_theta);
    end
end
m.aux_addCircularAirGap('ag',0,0,Rr,0,0,Rs,ceil(3/meshScale));

%% Solver and uniform magnetization through each rectangular magnet
s = emdlab_solvers_ms2d_tl3_ihnl(m);
s.setLengthUnit('mm');
s.setDepth(gv_Lstk);
% EMDLAB uses M = -HcB*direction. All layers share a pole axis.
% The direction is constant within each magnet and reverses every pole.
pmDir = zeros(gv_p,2);
for pole = 1:gv_p
    anglePM = gv_theta+(pole-1)*2*pi/gv_p;
    signPM = gv_polarity*(-1)^(pole-1);
    pmDir(pole,:) = signPM*[cos(anglePM),sin(anglePM)];
    for layer = 1:gv_Nfb
        zone = pmZones{layer,pole};
        s.setMagnetization(zone,gv_HcB,pmDir(pole,:));
        if signPM>0
            m.setMeshZoneColor(zone,240,100,65);
        else
            m.setMeshZoneColor(zone,55,135,220);
        end
    end
end

%% Distributed three-phase winding, three slots per pole per phase
s.defineCoil('phaseA');
s.defineCoil('phaseB');
s.defineCoil('phaseC');
pA = [1 2 3 10 11 12];
pA = [pA pA+18];
pB = pA+6;
pC = pA+3;
ntc = gv_Ntc*repmat([-1 -1 -1 1 1 1],1,2);
assert(isequal(sort([pA pB pC]),1:gv_Ns));
s.addMeshZones2Coil('phaseA',"sc"+string(pA),ntc,gv_kfill);
s.addMeshZones2Coil('phaseB',"sc"+string(pB),ntc,gv_kfill);
s.addMeshZones2Coil('phaseC',"sc"+string(pC),-ntc,gv_kfill);
Iabc = sqrt(2)*gv_Iph*cos(gv_alpha+[0 -2*pi/3 2*pi/3]);
s.setCoilCurrent('phaseA',Iabc(1));
s.setCoilCurrent('phaseB',Iabc(2));
s.setCoilCurrent('phaseC',Iabc(3));

%% Apply Az = 0 only at the shaft and stator outside diameter
bn = m.getfbn;
radius = hypot(m.nodes(bn,1),m.nodes(bn,2));
assert(~isempty(bn) && all(min(abs(radius-gv_Dsh/2),abs(radius-gv_OSD/2))<1e-5), ...
    'Unexpected internal free boundary. Inspect mesh connectivity.');
s.setAzBC(bn,0);
s.solve(150);

%% Field, torque and winding linkages at this single position
torqueNm = s.evalTorqueByArkkio('ag',gv_g);
lambdaABC = [s.evalCoilFluxLinkage('phaseA'),s.evalCoilFluxLinkage('phaseB'), ...
    s.evalCoilFluxLinkage('phaseC')];
fprintf('Y30BH effective relative permeability = %.4f\n',muPM/(4*pi*1e-7));
fprintf('Phase currents [A] = %.5g, %.5g, %.5g\n',Iabc);
fprintf('Phase linkages [Wb turn] = %.6g, %.6g, %.6g\n',lambdaABC);
fprintf('Static torque at %.2f mechanical deg = %.6g Nm\n',rad2deg(gv_theta),torqueNm);

% Area-weighted mean working point along each magnetization direction.
% Averages cannot establish local demagnetization margins.
Bpm_T = zeros(gv_Nfb,gv_p);
for layer = 1:gv_Nfb
    for pole = 1:gv_p
        z = m.mzs.(pmZones{layer,pole});
        idx = m.ezi(:,z.zi);
        bx = s.results.Bxg(idx);
        by = s.results.Byg(idx);
        Bpar = [bx(:),by(:)]*pmDir(pole,:).';
        ar = z.getAreaOfElements;
        Bpm_T(layer,pole) = dot(ar(:),Bpar)/sum(ar(:));
    end
end
Hpm_Am = (Bpm_T-gv_Br)/muPM;
disp('Mean B parallel [T], rows = layers, columns = poles');
disp(Bpm_T);
disp('Mean H parallel [kA/m], rows = layers, columns = poles');
disp(Hpm_Am/1e3);

m.showg;
s.plotBmagF(18,'rotor','stator',pmZones{:});
clim([0 1.8]);
s.plotBrBtOnCircle(0,0,(Rr+Rs)/2,1440);
