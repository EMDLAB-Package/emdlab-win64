% EMDLAB | Electrical Machines Design Laboratory
% Full-circle transient magnetic solver with concentric sliding interfaces.
% Isotropic TL3 elements, backward Euler and a consistent Newton tangent.
%
% m is a triangular mesh database with separately numbered interface rings.
% The angle of each gap is prescribed externally in mechanical radians.
% Coordinate arrays, element fields and permanent magnets stay in their
% material frames. Stored nodal A follows the same material nodes over time.
% Only the angular coupling changes when a region rotates.
%
% Use solveForInitialConditions before the first incremental displacement.
% solve(stopTime,timeStep) holds the current position throughout its loop.
% See README.md for installation, motion sequence and limitations.

classdef emdlab_solvers_mt2d_tl3_ihnlwm_sliding < handle & emdlab_solvers_mt2d_tlcp

    methods

        function obj = emdlab_solvers_mt2d_tl3_ihnlwm_sliding(m)

            % generate global mesh & set mesh pointer
            m.ggmesh;
            obj.m = m;
            names = obj.slidingNames();
            for k = 1:numel(names)
                gap = m.imzs.(names{k});
                gap.getInterfaceGlobalIDs();
            end

            % default settings for solver
            obj.solverSettings.relativeError = 1e-8;
            obj.solverSettings.maxIteration = 100;
            obj.solverSettings.relativeEnergyResidual = 1e-3;

            % set default properties of mesh zones
            for mzName = obj.m.getMeshZoneNames
                obj.setdp(mzName);
            end

        end

        function assignEdata(obj, InitNur)
            % Assemble constant material and field-circuit terms.
            % Each element remains in its local material frame.

            % check states
            % InitNur is the initial RELATIVE RELUCTIVITY, nu/nu0.
            if obj.isElementDataAssigned, return; end
            if nargin == 2
                validateattributes(InitNur,{'numeric'},{'real','finite','scalar','positive'});
            end

            % preparing mesh data
            obj.m.evalKeMeFe_TL3;
            timeHolder = tic;

            % allocation of memory
            obj.edata.MagneticReluctivity = zeros(1, obj.m.Ne);
            obj.edata.ElectricConductivity = zeros(1, obj.m.Ne);
            obj.edata.InternalCurrentDensity = zeros(1, obj.m.Ne);
            obj.edata.MagnetizationX = zeros(1, obj.m.Ne);
            obj.edata.MagnetizationY = zeros(1, obj.m.Ne);

            % getting mesh zones
            mzsName = fieldnames(obj.m.mzs);

            obj.edata.areAllLinear = true;
            % loop over mesh zones
            for i = 1:obj.m.Nmzs

                mzptr = obj.m.mzs.(mzsName{i});

                if ~obj.m.mts.(mzptr.material).MagneticPermeability.isIsotropic

                    error('The sliding TL3 solver requires isotropic materials.');

                elseif obj.m.mts.(mzptr.material).MagneticPermeability.isLinear

                    % The linear material stores absolute permeability in H/m.
                    obj.edata.MagneticReluctivity(obj.m.ezi(:, mzptr.zi)) = 1/obj.m.mts.(mzptr.material).MagneticPermeability.value;

                else

                    obj.edata.areAllLinear = false;
                    if nargin == 2
                        obj.edata.MagneticReluctivity(obj.m.ezi(:, mzptr.zi)) = InitNur * obj.pcts.nu0;
                    else
                        obj.edata.MagneticReluctivity(obj.m.ezi(:, mzptr.zi)) = 0.001 * obj.pcts.nu0;
                    end

                end

                % assigning Electric Conductivity for activated zones for eddy currents
                if mzptr.props.isEddyZone
                    obj.edata.ElectricConductivity(obj.m.ezi(:, mzptr.zi)) = obj.m.mts.(mzptr.material).ElectricConductivity.value;
                end

                % assigning Magnetization
                if mzptr.props.isMagnetized

                    M = mzptr.props.magnetization.getM(mzptr.getCenterOfElements);
                    obj.edata.MagnetizationX(obj.m.ezi(:, mzptr.zi)) = M(:, 1)';
                    obj.edata.MagnetizationY(obj.m.ezi(:, mzptr.zi)) = M(:, 2)';

                end

            end

            % evaluation of P and Q matrices of coils
            coilNames = fieldnames(obj.coils);

            for i = 1:obj.Ncoils
                % get coil pointer
                cptr = obj.coils.(coilNames{i});

                % initialize coil Pstranded, Psolid, Qvec, and R matrices for each coil arm
                cptr.Qvec = sparse(1,obj.m.Nn);
                for j = 1:cptr.NcoilArms
                    % pointer to coil arm
                    mzptr = obj.m.mzs.(cptr.coilArms(j));

                    % coil arm turns density
                    k = mzptr.props.turns/mzptr.getArea;

                    % For stranded conductors
                    % initialize value matrix
                    val = zeros(3,obj.m.Ne);
                    val(:,obj.m.ezi(:,mzptr.zi)) = k * obj.m.mtcs.Fe(:,obj.m.ezi(:,mzptr.zi));

                    % store matrices
                    mzptr.props.Pstranded = sparse(obj.m.cl', ones(3, obj.m.Ne), val);
                    mzptr.props.Qvec = mzptr.props.Pstranded' * obj.getDepth;
                    cptr.Qvec = cptr.Qvec + mzptr.props.direction * mzptr.props.Qvec;

                    % For solid conductors
                    % initialize value matrix
                    val = zeros(3,obj.m.Ne);
                    val(:,obj.m.ezi(:,mzptr.zi)) = (obj.m.mts.(mzptr.material).ElectricConductivity.value * obj.units.k_length^2/obj.getDepth) * ...
                        obj.m.mtcs.Fe(:,obj.m.ezi(:,mzptr.zi));
                    mzptr.props.Psolid = sparse(obj.m.cl', ones(3,obj.m.Ne), val);

                end

            end

            obj.dispMessageLine('Initialization of material and force data completed.', timeHolder);

            % Construction coils related matrices
            timeHolder = tic;

            % check windings
            obj.checkCoils;

            % Allocate sparse field/circuit blocks, including empty circuits.
            obj.mtcs.K21 = sparse(obj.NcoilArms,obj.m.Nn);
            obj.mtcs.K31 = sparse(obj.Ncoils,obj.m.Nn);
            obj.mtcs.K12 = sparse(obj.m.Nn,obj.NcoilArms);
            obj.mtcs.K22 = sparse(obj.NcoilArms,obj.NcoilArms);
            obj.mtcs.K32 = sparse(obj.Ncoils,obj.NcoilArms);
            obj.mtcs.K13 = sparse(obj.m.Nn,obj.Ncoils);
            obj.mtcs.K23 = sparse(obj.NcoilArms,obj.Ncoils);
            obj.mtcs.K33 = sparse(obj.Ncoils,obj.Ncoils);
            obj.mtcs.Ksx = sparse(obj.NstarConnections,obj.m.Nn+obj.NcoilArms+obj.Ncoils);
            obj.mtcs.Ksy = sparse(obj.m.Nn+obj.NcoilArms+obj.Ncoils,obj.NstarConnections);
            obj.mtcs.Kss = sparse(obj.NstarConnections,obj.NstarConnections);

            % construction of matrices
            for i = 1:obj.Ncoils
                % get coil pointer
                cptr = obj.coils.(coilNames{i});
                % set coil current-voltage equation; the unknown is coil current
                if ~cptr.isCageMember
                    if cptr.isCurrentFed
                        % force current fed
                        obj.mtcs.K33(cptr.ci, cptr.ci) = 1;
                    else
                        % set coil Qvec to calculate total coil flux linkage
                        obj.mtcs.K31(cptr.ci,:) = cptr.Qvec;

                        % set coil resistance
                        obj.mtcs.K33(cptr.ci, cptr.ci) = cptr.Rdc;
                    end
                end
                % Assemble the field source and arm equations.
                if cptr.isStranded
                    % set Pvector of stranded mesh zones
                    for j = 1:cptr.NcoilArms
                        % pointer to coil arm
                        mzptr = obj.m.mzs.(cptr.coilArms(j));
                        obj.mtcs.K12(:,mzptr.props.cai) = -mzptr.props.Pstranded;
                        obj.mtcs.K22(mzptr.props.cai,mzptr.props.cai) = 1;
                        obj.mtcs.K23(mzptr.props.cai,cptr.ci) =  -mzptr.props.direction;
                    end
                else
                    % set Pvector of solid mesh zones
                    for j = 1:cptr.NcoilArms
                        % pointer to coil arm
                        mzptr = obj.m.mzs.(cptr.coilArms(j));
                        obj.mtcs.K12(:,mzptr.props.cai) = -mzptr.props.Psolid;
                        obj.mtcs.K21(mzptr.props.cai,:) = mzptr.props.Qvec;
                        obj.mtcs.K22(mzptr.props.cai,mzptr.props.cai) = -1;
                        obj.mtcs.K23(mzptr.props.cai,cptr.ci) =  mzptr.props.direction * mzptr.props.Rdc;
                    end
                end
            end

            % set voltage-current equation of cages
            cageNames = fieldnames(obj.cages);
            for i = 1:obj.Ncages
                % get pointer to cage
                cptr = obj.cages.(cageNames{i});

                % set voltage coefficienct matrix
                cptr.updateKuKrKl;
                obj.mtcs.K32(cptr.ciStart:cptr.ciEnd, cptr.caiStart:cptr.caiEnd) = cptr.Ku;

            end

            % set voltage-current equation of star connections
            starConnectionNames = fieldnames(obj.starConnections);
            for i = 1:obj.NstarConnections
                % get pointer to star connection
                scptr = obj.starConnections.(starConnectionNames{i});

                % set voltage coefficienct matrix
                obj.mtcs.Ksy(scptr.ci + obj.m.Nn + obj.NcoilArms,i) = -1;
                obj.mtcs.Ksx(i,scptr.ci + obj.m.Nn + obj.NcoilArms) = 1;

            end

            obj.dispMessageLine('Coils related matrices are constructed.', timeHolder);

            % Construction of [K], [M] and [Fm]
            timeHolder = tic;

            % Assembeling [Fm]
            % assembling the load vector due to magnets
            obj.mtcs.Fm = (obj.edata.MagnetizationX .* obj.m.mtcs.FeMx + obj.edata.MagnetizationY .* obj.m.mtcs.FeMy) * (obj.units.k_length * obj.units.k_magnetisation);
            obj.mtcs.Fm = sparse(obj.m.cl', ones(3,obj.m.Ne), obj.mtcs.Fm,obj.m.Nn,1);

            % Assembeling [K]
            [Iindex, Jindex] = emdlab_flib_getij(3,1);
            Iindex = obj.m.cl(:, Iindex)';
            Jindex = obj.m.cl(:, Jindex)';
            obj.mtcs.K11 = sparse(Iindex, Jindex, obj.edata.MagneticReluctivity .* obj.m.mtcs.Ke);
            obj.mtcs.M11 = sparse(Iindex, Jindex, obj.edata.ElectricConductivity .* obj.m.mtcs.Me * obj.units.k_length^2);
            obj.dispMessageLine('Construction of [K], [M], and [Fm] completed.', timeHolder);

            % initialize results with zero A
            obj.results.A = zeros(obj.m.Nn, 1);
            obj.results.VICoilArms = zeros(obj.NcoilArms, 1);
            obj.results.ICoils = zeros(obj.Ncoils, 1);

            % change states
            obj.isElementDataAssigned = true;

        end

        function solveForInitialConditions(obj)
            % Prescribe initial winding currents and solve the static field.
            if obj.isSolvedForInitialConditions, return; end
            obj.assignEdata();
            obj.advanceSliding(0);
            obj.isSolvedForInitialConditions = true;
        end

        function obj = solveForOneTimeStep(obj,DeltaTime)
            % Advance by DeltaTime seconds at the current mechanical position.
            validateattributes(DeltaTime,{'double'},{'real','scalar','positive','finite'});
            obj.solveForInitialConditions();
            if ~obj.isElementDataAssigned
                error('Model data changed after initialization. Reinitialize the solver.');
            end
            obj.advanceSliding(DeltaTime);
        end

        function solve(obj,stopTime,timeStep)
            % Include a final partial step when stopTime is off the time grid.
            validateattributes(stopTime,{'double'},{'scalar','finite','real','nonnegative'});
            validateattributes(timeStep,{'double'},{'scalar','finite','real','positive'});
            obj.solveForInitialConditions();
            while obj.simTime(end) < stopTime
                left = stopTime-obj.simTime(end);
                dt = min(left,timeStep);
                if left-dt <= 8*eps(stopTime), dt = left; end
                obj.solveForOneTimeStep(dt);
            end
        end

        function defineMovingRegionSliding(obj,name,zones,interfaceName)
            % name identifies the rigid body. zones lists its physical zones.
            % interfaceName is the base key in m.imzs, optional for one gap.
            names = obj.slidingNames();
            if nargin < 4
                if numel(names) ~= 1, error('Specify the interface name.'); end
                interfaceName = names{1};
            end
            interfaceName = char(interfaceName);
            if ~any(strcmp(interfaceName,names)), error('Unknown sliding interface.'); end
            gap = obj.m.imzs.(interfaceName);
            zones = reshape(string(zones),1,[]);
            moving = string(interfaceName)+"_"+string(gap.movingBoundary);
            other = setdiff(string(interfaceName)+["_inner","_outer"],moving);
            if any(zones == other), error('Remove the stationary gap zone from zones.'); end
            zones = unique([zones,moving],'stable');
            defineMovingRegionSliding@emdlab_solvers_mt2d_tlcp(obj,name,zones);
            mr = obj.movingRegions.(name);
            mr.interface = interfaceName;
            mr.idx = unique(mr.idx(:));
        end

        function defineMovingRegion(obj,name,zones,interfaceName)
            % Accept the standard motion API with the interface base name.
            obj.defineMovingRegionSliding(name,zones,interfaceName);
        end

        function rotateMovingRegion(obj,name,rotAngle,varargin)
            % Increment in radians about the stored center. An optional
            % [xc yc] or xc,yc is checked by the gap object.
            name = obj.checkMovingRegionExistence(name);
            mr = obj.movingRegions.(name);
            gap = obj.m.imzs.(mr.interface);
            if ~any(mr.meshZones == string(mr.interface)+"_"+string(gap.movingBoundary))
                error('The moving side changed after region definition.');
            end
            gap.rotate(rotAngle,varargin{:});
            mr.motionHistory(end+1,:) = [0 0 gap.center double(rotAngle)];
        end

        function [master,slave,W] = slidingMap(obj,name)
            % A(slave) = W*A(master). The moving ring samples the fixed ring.
            % A positive inner displacement samples larger outer angles.
            gap = obj.m.imzs.(name);
            [inner,outer] = gap.getInterfaceGlobalIDs();
            master = outer(:);
            slave = inner(:);
            angle = gap.relativeAngle;
            if strcmp(gap.movingBoundary,'outer')
                master = inner(:);
                slave = outer(:);
                angle = -angle;
            end
            n = gap.Nslide;
            shift = mod(angle,2*pi)*(n/(2*pi));
            if abs(shift-round(shift)) <= 32*eps(double(n))
                shift = round(shift);
            end
            left = floor(shift);
            w = shift-left;
            i = (1:n).';
            j = mod(i-1+left,n)+1;
            W = sparse([i;i],[j;mod(j,n)+1], ...
                [repmat(1-w,n,1);repmat(w,n,1)],n,n);
        end
    end

    methods (Access = private)
        function names = slidingNames(obj)
            names = fieldnames(obj.m.imzs);
            names = names(cellfun(@(k) isa(obj.m.imzs.(k), ...
                'emdlab_mcs_circularAirGapSliding'),names));
            if isempty(names), error('Register a circular sliding interface first.'); end
        end

        function [T,b] = reduction(obj,n)
            % Express the complete solution as T*q+b. Unconstrained circuit
            % variables pass through unchanged. Apply the transpose to all
            % equations so both sides contribute to the field balance.
            bc = obj.bcs;
            bc.updateAll();
            if bc.Nn || bc.Nr
                error('Explicit Neumann and Robin loads are unsupported.');
            end
            D = bc.iD(:);
            if isempty(D), error('Set an external Az reference before solving.'); end
            b = zeros(n,1);
            b(D) = bc.vD(:);
            T = speye(n);
            free = true(n,1);
            free(D) = false;
            names = obj.slidingNames();
            used = false(n,1);
            for k = 1:numel(names)
                [m,s,W] = obj.slidingMap(names{k});
                ids = [m;s];
                if any(used(ids) | ~free(ids))
                    error('Sliding rings must be separate and free of prescribed Az.');
                end
                used(ids) = true;
                free(s) = false;
                T(s,m) = W;
            end
            % Preserve independent odd and even node pairs away from contact.
            m = [bc.mOP(:);bc.mEP(:)];
            s = [bc.sOP(:);bc.sEP(:)];
            signs = [-ones(numel(bc.mOP),1);ones(numel(bc.mEP),1)];
            if ~isempty(s)
                if any(used([m;s])) || numel(unique([m;s])) ~= 2*numel(s)
                    error('Periodic node pairs must be disjoint and off the sliding rings.');
                end
                for j = 1:numel(s)
                    a = m(j); z = s(j);
                    if ~free(a) || ~free(z)
                        if ~free(a) && ~free(z) && b(z) ~= signs(j)*b(a)
                            error('Inconsistent periodic and prescribed values.');
                        end
                        if free(a), b(a) = signs(j)*b(z); end
                        b(z) = signs(j)*b(a);
                        free(a) = false;
                    else
                        T(z,a) = signs(j);
                    end
                    free(z) = false;
                end
            end
            T = T(:,free);
        end

        function [K,F] = systemBlocks(obj,dt,t)
            % dt=0 prescribes every initial current, including cage currents.
            % For dt>0 use the previous full material-frame state in M*A/dt.
            M = obj.mtcs;
            coils = fieldnames(obj.coils);
            f = zeros(obj.Ncoils,1);
            h = zeros(obj.NcoilArms,1);
            for k = 1:numel(coils)
                c = obj.coils.(coils{k});
                if c.isCurrentFed && ~c.isCageMember
                    f(c.ci) = c.getCurrent(t);
                elseif dt == 0
                    f(c.ci) = c.initialCurrent;
                elseif ~c.isCageMember
                    f(c.ci) = c.getVoltage(t);
                end
            end
            if dt == 0
                K = [M.K11 M.K12 M.K13
                     0*M.K21 M.K22 M.K23
                     0*M.K31 0*M.K32 speye(obj.Ncoils)];
                F = [M.Fm;h;f];
                return
            end
            prev = obj.results.A;
            R = M.K33;
            cages = fieldnames(obj.cages);
            for k = 1:numel(cages)
                cage = obj.cages.(cages{k});
                j = cage.ciStart:cage.ciEnd;
                R(j,j) = cage.Kr+cage.Kl/dt;
                f(j) = cage.Kl*obj.results.ICoils(j)/dt;
            end
            K = [M.K11+M.M11/dt M.K12 M.K13
                 M.K21/dt M.K22 M.K23
                 M.K31/dt M.K32 R];
            K = [K M.Ksy; M.Ksx M.Kss];
            F = [M.Fm+M.M11*prev/dt; M.K21*prev/dt; ...
                 f+M.K31*prev/dt; zeros(obj.NstarConnections,1)];
        end

        function [K,dnu] = materialMatrix(obj,K0,A,I,J)
            % Evaluate nu(B^2) at the current iterate in the material frame.
            obj.results.A = A;
            obj.evalBe();
            B2 = obj.results.Bxg.^2 + obj.results.Byg.^2;
            nu = obj.edata.MagneticReluctivity;
            dnu = zeros(1,obj.m.Ne);
            for k = 1:obj.m.Nmts
                law = obj.m.mts.(obj.m.materialNames(k));
                e = obj.m.emi(k,:);
                if law.MagneticPermeability.isLinear || ~any(e), continue; end
                nu(e) = ppval(law.vB2,B2(e));
                dnu(e) = ppval(law.dvdB2,B2(e));
                if any(~isfinite(nu(e)) | nu(e)<=0 | ~isfinite(dnu(e)))
                    error('Invalid reluctivity or derivative in %s at up to %.6g T.', ...
                        char(obj.m.materialNames(k)),sqrt(max(B2(e))));
                end
            end
            obj.edata.MagneticReluctivity = nu;
            K = K0;
            n = obj.m.Nn;
            % Retain the mass term and the full field/circuit coupling.
            K(1:n,1:n) = K0(1:n,1:n)-obj.mtcs.K11+ ...
                sparse(I,J,nu.*obj.m.mtcs.Ke,n,n);
        end

        function x = checkedSolve(~,K,rhs)
            x = full(K\rhs);
            if any(~isfinite(x)) || ~isreal(x)
                error('Nonfinite solution. Check the field reference and circuit connections.');
            end
        end

        function advanceSliding(obj,dt)
            % Assemble once at the target position and reuse the reduction
            % throughout the predictor, residual and Newton corrections.
            t = obj.simTime(end)+dt;
            if ~isfinite(t) || (dt>0 && t<=obj.simTime(end))
                error('Time increment is outside the representable range.');
            end
            [K0,F] = obj.systemBlocks(dt,t);
            [T,b] = obj.reduction(numel(F));
            q = obj.checkedSolve(T'*(K0*T),T'*(F-K0*b));
            x = T*q+b;
            n = obj.m.Nn;
            old = obj.results;
            oldNu = obj.edata.MagneticReluctivity;
            oldBe = obj.isBeEvaluated;
            oldBn = obj.isBnEvaluated;
            h = struct('iterations',0,'relativeError',[], ...
                'relativeEnergyResidual',[],'totalEnergy',[],'totalConergy',[]);
            try
                obj.results.A = x(1:n);
                obj.evalBe();
                if ~obj.edata.areAllLinear
                    [i,j] = emdlab_flib_getij(3,1);
                    I = obj.m.cl(:,i)';
                    J = obj.m.cl(:,j)';
                    [K,dnu] = obj.materialMatrix(K0,x(1:n),I,J);
                    [energy,~] = obj.evalTotalEnergyCoenergy();
                    ok = false;
                    for k = 1:obj.solverSettings.maxIteration
                        % The unconstrained residual includes contact reactions.
                        % Only its projection onto admissible variations vanishes.
                        r = T'*(F-K*x);
                        G = emdlab_m2d_tl3_evalG(obj.m.cl,obj.m.mtcs.Ke, ...
                            obj.m.JIT,obj.results.A,dnu)/obj.units.k_length^2;
                        tangent = K;
                        tangent(1:n,1:n) = K(1:n,1:n)+sparse(I,J,G,n,n);
                        dq = obj.checkedSolve(T'*(tangent*T),r);
                        % Backtrack when the projected residual increases.
                        base = norm(r);
                        for cut = 0:12
                            trial = q+2^(-cut)*dq;
                            y = T*trial+b;
                            [Kt,der] = obj.materialMatrix(K0,y(1:n),I,J);
                            rt = norm(T'*(F-Kt*y));
                            floorR = 128*eps*norm(abs(T')*(abs(F)+abs(Kt)*abs(y)));
                            if rt <= base+floorR, break; end
                        end
                        if ~isfinite(rt) || rt > base+floorR
                            error('Newton line search failed at t=%.9g s, iteration %d.',t,k);
                        end
                        [E,C] = obj.evalTotalEnergyCoenergy();
                        % Test the full correction so damping alone cannot
                        % produce a false convergence indication.
                        err = norm(T*dq)/max(norm(y),realmin);
                        de = abs(E-energy)/max([abs(E),abs(energy),realmin]);
                        h.iterations = k;
                        h.relativeError(k) = err;
                        h.totalEnergy(k) = E;
                        h.totalConergy(k) = C;
                        h.relativeEnergyResidual(k) = de;
                        if obj.monitorResiduals
                            fprintf('t=%.8g  k=%d  update=%.3e  energy=%.3e  residual=%.3e\n', ...
                                t,k,err,de,rt);
                        end
                        q = trial; x = y; K = Kt; dnu = der; energy = E;
                        if err <= obj.solverSettings.relativeError && ...
                                de <= obj.solverSettings.relativeEnergyResidual
                            ok = true;
                            break
                        end
                    end
                    if ~ok, error('Newton iteration limit reached at t=%.9g s.',t); end
                else
                    [h.totalEnergy,h.totalConergy] = obj.evalTotalEnergyCoenergy();
                end
                obj.results.VICoilArms = x(n+(1:obj.NcoilArms));
                obj.results.ICoils = x(n+obj.NcoilArms+(1:obj.Ncoils));
                obj.evalHe();
                obj.evalBn();
                obj.evalHn();
            catch ex
                obj.results = old;
                obj.edata.MagneticReluctivity = oldNu;
                obj.isBeEvaluated = oldBe;
                obj.isBnEvaluated = oldBn;
                rethrow(ex);
            end
            % Commit exactly one current and flux-linkage sample per time.
            idx = numel(obj.simTime)+(dt>0);
            coils = fieldnames(obj.coils);
            for k = 1:numel(coils)
                c = obj.coils.(coils{k});
                c.current(idx) = obj.results.ICoils(c.ci);
                c.fluxLinkage(idx) = c.Qvec*obj.results.A;
            end
            obj.solverHistory = h;
            obj.simTime(idx) = t;
            obj.isResultsValid = true;
        end
    end
end
