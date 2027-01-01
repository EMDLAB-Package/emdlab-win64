% EMDLAB: Electrical Machines Design Laboratory
% 2-dimensional thermal-static solver based on thermal netwrok theory

classdef emdlab_solvers_ts2d_tn < handle

    properties (SetAccess = protected)

        % solver mesh
        m (1,1);

        % internal & boundary conditions
        excitations (1,1) struct;

        % contacts
        contacts (1,1) struct;

        % elements data
        edata (1,1) struct;

        % results
        results (1,1) struct;

        % matrix containing source terms due to aisotropy
        kxySV (:,:) double;

        % initial temperature assumption for iterative solver
        initialTemperature (1,1) double = 25;

        % depth of problem
        depth (1,1) double {mustBePositive} = 1;

        % units
        units (1,1) emdlab_phy_units;

        % physical constants
        pcts (1,1) emdlab_phy_constants = emdlab_phy_constants;

        % solver Properties
        solverSettings (1,1) struct
        solverHistory (1,1) struct
        monitorResiduals (1,1) logical = false;
        solverIndex = 1;

        % states
        isBeEvaluated (1,1) logical = false;
        isBnEvaluated (1,1) logical = false;
        isElementDataAssigned (1,1) logical = false;
        isResultsValid (1,1) logical = false;

        meshType (1,:) char = '';
        NR (1,1) double;

    end

    properties (Dependent = true)

        % number of excitations
        Nex (1,1) double;

    end

    methods
        %% Constructor and Destructor
        function obj = emdlab_solvers_ts2d_tn(m)

            % identify mesh type
            switch class(m)

                case 'emdlab_m2d_tmdb'
                    obj.meshType = 'tm';
                    obj.NR = 3;
                    m.evalJIT;

                case 'emdlab_m2d_qmdb'
                    obj.meshType = 'qm';
                    obj.NR = 4;

                case 'emdlab_m2d_qtmdb'
                    obj.meshType = 'qtm';
                    obj.NR = 4;

                otherwise
                    error('EMDLAB:TS2D:InvalidMesh', ...
                        ['Mesh must be an instance of emdlab_m2d_tmdb, ', ...
                        'emdlab_m2d_qmdb or emdlab_m2d_qtmdb.']);

            end

            % generate global mesh
            m.ggmesh;
            obj.m = m;

            % initialize physical units
            obj.units = emdlab_phy_units;

            % initialize mesh zone properties
            for mzName = obj.m.getMeshZoneNames
                obj.setdp(mzName);
            end

            % default solver settings
            obj.solverSettings.relativeError = 1e-3;
            obj.solverSettings.maxIteration = 200;

        end

        function delete(obj)

            % delete internally created objects
            if ~isempty(obj.units) && isvalid(obj.units)
                delete(obj.units);
            end

        end

        %% Unit Manager
        function setLengthUnit(obj, unitValue)
            obj.units.setQuantityUnit('length', unitValue);
        end

        function setUnit(obj, varargin)
            obj.units.setQuantityUnit(varargin{:});
        end

        %% Design Properties
        function setDepth(obj, value)
            obj.depth = value;
        end

        function y = getDepth(obj)
            y = obj.depth * obj.units.k_length;
        end

        %% solver properties for mesh zones
        function setdp(obj, mzName)
            % set default properties of a mesh zone

            obj.m.mzs.(mzName).props.isExcited = false;
            obj.m.mzs.(mzName).props.isCoilArm = false;
            obj.m.mzs.(mzName).props.isCoilMember = false;
            obj.m.mzs.(mzName).props.isMagnetized = false;
            %             obj.makeFalse_isElementDataAssigned;

        end

        function rotateMeshZone(obj, mzName, varargin)

            mzName = obj.m.checkMeshZoneExistence(mzName);
            obj.m.rotateMeshZone(mzName, varargin{:});

            if obj.m.mzs.(mzName).props.isMagnetized
                obj.m.mzs.(mzName).props.magnetization.rotate(varargin{:});
            end

        end

        %% Solver Functions
        function setSolverIndex(obj, value)
            obj.solverIndex = value;
        end

        function assignElementData(obj)

            % check solver state
            if obj.isElementDataAssigned
                return;
            end

            % allocate memory
            obj.edata.ThermalConductivity = zeros(3,obj.m.Ne);
            obj.edata.ux = zeros(obj.m.Ne,2);
            obj.edata.uy = zeros(obj.m.Ne,2);

            % initialize material flags
            obj.edata.areAllTemperatureIndependent = true;
            obj.edata.areAllHomogeneous = true;
            obj.edata.areAllIsotropic = true;

            % loop over mesh zones
            for mzName = obj.m.getMeshZoneNames

                % mesh zone pointer
                mz = obj.m.mzs.(mzName);

                % thermal conductivity pointer
                k = obj.m.mts.(mz.material).ThermalConductivity;

                % element indices
                idx = obj.m.ezi(:,mz.zi);

                % material coordinate system
                cs = obj.m.cs.(mz.orientation);

                % assign element orientation
                obj.edata.ux(idx,:) = repmat(cs.ux(1:2),mz.Ne,1);
                obj.edata.uy(idx,:) = repmat(cs.uy(1:2),mz.Ne,1);

                % update material flags
                if k.isTemperatureDependent
                    obj.edata.areAllTemperatureIndependent = false;
                end

                if ~k.isHomogeneous
                    obj.edata.areAllHomogeneous = false;
                end

                if ~k.isIsotropic
                    obj.edata.areAllIsotropic = false;
                end

                % assign thermal conductivity
                if ~k.isTemperatureDependent

                    if k.isHomogeneous

                        if k.isIsotropic

                            % Case 1: Temperature-independent, homogeneous, isotropic
                            obj.edata.ThermalConductivity(:,idx) = k.value;

                        else

                            % Case 2: Temperature-independent, homogeneous, anisotropic
                            obj.edata.ThermalConductivity(1,idx) = k.value(1);
                            obj.edata.ThermalConductivity(2,idx) = k.value(2);
                            obj.edata.ThermalConductivity(3,idx) = k.value(3);

                        end

                    else

                        if k.isIsotropic

                            % Case 3: Temperature-independent, non-homogeneous, isotropic
                            error('Case 3 is not implemented yet.');

                        else

                            % Case 4: Temperature-independent, non-homogeneous, anisotropic
                            error('Case 4 is not implemented yet.');

                        end

                    end

                else

                    if k.isHomogeneous

                        if k.isIsotropic

                            % Case 5: Temperature-dependent, homogeneous, isotropic
                            error('Case 5 is not implemented yet.');

                        else

                            % Case 6: Temperature-dependent, homogeneous, anisotropic
                            error('Case 6 is not implemented yet.');

                        end

                    else

                        if k.isIsotropic

                            % Case 7: Temperature-dependent, non-homogeneous, isotropic
                            error('Case 7 is not implemented yet.');

                        else

                            % Case 8: Temperature-dependent, non-homogeneous, anisotropic
                            error('Case 8 is not implemented yet.');

                        end

                    end

                end

            end

            % update solver state
            obj.isElementDataAssigned = true;

        end

        function solve(obj)

            % initialize solver state
            obj.isResultsValid = false;

            % initialize solver history
            obj.solverHistory = struct();
            obj.solverHistory.relativeError = [];

            % initialize results
            obj.results = struct();

            % assign element data
            obj.assignElementData;

            % initialize thermal resistances
            resistances = inf(obj.m.Ne,obj.NR);

            % problem depth in meters
            z = obj.getDepth;

            % store source term due to anisotropy
            obj.kxySV = zeros(obj.m.Ne,obj.NR);

            % calculate element centers
            elementCenter = obj.m.getCenterOfElements;

            % calculate edge centers
            edgeCenter = obj.m.getCenterOfEdges;

            % initialize element modifiers
            elm = zeros(obj.m.Ne,obj.NR);

            % loop over elements to calculate resistances of each element
            for i = 1:obj.m.Ne

                % thermal conductivity
                kx = obj.edata.ThermalConductivity(1,i);
                ky = obj.edata.ThermalConductivity(2,i);

                % material orientation
                ux = obj.edata.ux(i,:);
                uy = obj.edata.uy(i,:);

                % element center
                Ci = elementCenter(i,:);

                % loop over element edges
                for j = 1:obj.NR

                    % edge index
                    edge = abs(obj.m.elements(i,j));

                    % skip unused edges in mixed meshes
                    if edge == 0
                        continue;
                    end

                    % edge center and normal vector
                    F = edgeCenter(edge,:);
                    n = obj.m.nEdges(edge,:);

                    % neighboring element index
                    nb = obj.m.nbs(i,j);

                    if nb

                        % internal edge
                        Cj = elementCenter(nb,:);

                        % direction between element centers
                        d = Cj - Ci;
                        uij = d / norm(d);

                        % element modifier
                        elm(i,j) = abs(dot(uij,n));

                        % distance from element center to interface
                        die = abs(dot(F-Ci,n)) / elm(i,j);

                    else

                        % boundary edge
                        d = F - Ci;
                        die = norm(d);
                        uij = d / die;

                        % element modifier
                        elm(i,j) = abs(dot(uij,n));

                    end

                    % directional thermal conductivity
                    kij = kx * dot(ux,uij)^2 + ky * dot(uy,uij)^2;

                    % anisotropic cross-conduction coefficient
                    obj.kxySV(i,j) = (kx-ky) * dot(ux,uij) * dot(uy,uij);

                    % calculate thermal resistance
                    resistances(i,j) = die/(kij*z*obj.m.el(i,j)*elm(i,j));

                end

            end

            % initialize conductance matrix and source vector
            [indexI,indexJ,value,sourceVector] = buildGMatrixSVector(obj, resistances);

            % apply excitation conditions
            exNames = obj.getExcitationNames;

            % loop over excitations
            for i = 1:numel(exNames)

                % excitation pointer
                exptr = obj.excitations.(exNames(i));

                % apply excitation based on its type
                switch exptr.type

                    case 'fixed-temperature'

                        % apply fixed temperature boundary condition
                        [value, sourceVector] = applyFixedTemperatureBC(obj, ...
                            exptr.idx, value, sourceVector, resistances, ...
                            exptr.value);

                    case 'convection'

                        % apply convection boundary condition
                        [value, sourceVector] = applyConvectionBC(obj, ...
                            exptr.idx, value, sourceVector, resistances, ...
                            exptr.Tinf, exptr.hValue);

                    case 'radiation'

                        % radiation boundary condition
                        error('Radiation boundary condition is not implemented yet.');

                    case 'heat-flux'

                        % apply heat flux boundary condition
                        sourceVector = applyHeatFluxBC(obj, ...
                            exptr.idx, sourceVector, exptr.value);

                    case 'internal-heat-source'

                        % apply internal heat generation
                        sourceVector = applyIHG(obj, ...
                            exptr.mzName, sourceVector, exptr.value);

                end

            end

            % apply thermal contact conditions
            cNames = obj.getContactsNames;

            % loop over thermal contacts
            for i = 1:numel(cNames)

                % contact pointer
                cptr = obj.contacts.(cNames(i));

                % apply thermal contact resistance
                value = obj.applyContact(cptr.idx, value, cptr.hValue);

            end

            % construct global thermal conductance matrix
            G_maxtrix = sparse(indexI, indexJ, value, obj.m.Ne, obj.m.Ne);

            % solve for element temperatures
            obj.results.T = G_maxtrix \ sourceVector;

            % evaluate nodal temperatures
            obj.evalTn;

            % iterative solution for anisotropic materials
            if ~obj.edata.areAllIsotropic

                % initialize iteration parameters
                iter = 0;
                err = inf;

                % factorize global conductance matrix
                G_decomposition = decomposition(G_maxtrix);

                % iterative solution
                while iter < obj.solverSettings.maxIteration && ...
                        err > obj.solverSettings.relativeError

                    % initialize updated source vector
                    sourceVectorU = sourceVector;

                    % loop over elements
                    for i = 1:obj.m.Ne

                        % skip isotropic elements
                        if obj.edata.ThermalConductivity(1,i) == ...
                                obj.edata.ThermalConductivity(2,i)
                            continue;
                        end

                        % get nodal temperatures in counterclockwise order
                        Tij = obj.results.Tn(obj.m.cl(i,[1:obj.NR,1]));

                        % loop over element edges
                        for j = 1:obj.NR

                            % edge index
                            edge = abs(obj.m.elements(i,j));

                            % apply anisotropic correction to internal edges
                            if ~obj.m.bedges(edge)

                                sourceVectorU(i) = sourceVectorU(i) + ...
                                    z * obj.kxySV(i,j) * ...
                                    (Tij(j) - Tij(j+1)) * elm(i,j);

                            end

                        end

                    end

                    % store previous element temperatures
                    Told = obj.results.T;

                    % solve for updated element temperatures
                    obj.results.T = G_decomposition \ sourceVectorU;

                    % evaluate updated nodal temperatures
                    obj.evalTn;

                    % update iteration counter
                    iter = iter + 1;

                    % calculate relative error
                    err = norm(obj.results.T-Told,2) / ...
                        max(norm(obj.results.T,2),eps);

                    % check numerical stability
                    if ~isfinite(err)
                        error('Non-finite relative error detected during iteration.');
                    end

                    % store convergence history
                    obj.solverHistory.relativeError(end+1) = err;

                    % display convergence information
                    if obj.monitorResiduals
                        fprintf('Iteration #%03d, Relative Error = %.2e\n', ...
                            iter,err);
                    end

                end

                % check convergence
                if err > obj.solverSettings.relativeError
                    warning('Solver did not converge after %d iterations.', ...
                        obj.solverSettings.maxIteration);
                end

            end

            % number of edges
            Nedges = size(obj.m.edges,1);

            % initialize heat flow through edges
            obj.results.qe = zeros(Nedges,1);

            % loop over edges
            for k = 1:Nedges

                % skip boundary edges
                if obj.m.bedges(k)
                    continue;
                end

                % index of left element
                i = obj.m.edges(k,5);

                % index of right element
                j = obj.m.edges(k,7);

                % calculate net heat flow through internal edge [W]
                obj.results.qe(k) = (obj.results.T(j) - ...
                    obj.results.T(i)) * G_maxtrix(i,j);

            end

            % calculate heat flow through boundary edges
            for k = 1:numel(exNames)

                % excitation pointer
                exptr = obj.excitations.(exNames(k));

                % skip internal heat generation
                if strcmp(exptr.type,'internal-heat-source')
                    continue;
                end

                % loop over boundary edges
                for i = exptr.idx(:)'

                    % identify adjacent element and heat flow direction
                    if obj.m.edges(i,4)

                        % right element
                        eIndex = obj.m.edges(i,7);
                        j = obj.m.edges(i,8);
                        s = 1;

                    else

                        % left element
                        eIndex = obj.m.edges(i,5);
                        j = obj.m.edges(i,6);
                        s = -1;

                    end

                    % boundary surface area [m^2]
                    A = z * obj.m.edgeLength(i) * obj.units.k_length;

                    % calculate heat flow based on boundary condition
                    switch exptr.type

                        case 'fixed-temperature'

                            % evaluate boundary temperature
                            if isa(exptr.value,'function_handle')
                                Tb = exptr.value(edgeCenter(i,1),edgeCenter(i,2));
                            else
                                Tb = exptr.value;
                            end

                            % calculate heat flow [W]
                            obj.results.qe(i) = s * ...
                                (Tb - obj.results.T(eIndex)) / ...
                                resistances(eIndex,j);

                        case 'convection'

                            % evaluate convection coefficient
                            if isa(exptr.hValue,'function_handle')
                                hValue = exptr.hValue(edgeCenter(i,1),edgeCenter(i,2));
                            else
                                hValue = exptr.hValue;
                            end

                            % calculate heat flow [W]
                            obj.results.qe(i) = s * ...
                                (exptr.Tinf - obj.results.T(eIndex)) / ...
                                (resistances(eIndex,j) + 1/(hValue*A));

                        case 'radiation'

                            % radiation boundary condition
                            error('Radiation boundary condition is not implemented yet.');

                        case 'heat-flux'

                            % evaluate boundary heat flux
                            if isa(exptr.value,'function_handle')
                                qValue = exptr.value(edgeCenter(i,1),edgeCenter(i,2));
                            else
                                qValue = exptr.value;
                            end

                            % calculate heat flow [W]
                            obj.results.qe(i) = s * qValue * A;

                    end

                end

            end

            obj.isResultsValid = false;

        end

        function y = calculateNetHeatCrossingBoundaryEdges(obj, idx)

            % initialize net heat flow [W]
            y = 0;

            % loop over boundary edges
            for i = idx(:)'

                % determine heat flow direction
                if obj.m.edges(i,4)
                    y = y + obj.results.qe(i);
                else
                    y = y - obj.results.qe(i);
                end

            end

        end

        function y = calculateNetHeatCrossingContact(obj, cName)

            % check contact existence
            cName = obj.checkContactExistence(cName);

            % contact edge indices
            idx = obj.contacts.(cName).idx;

            % first mesh zone index
            zi = obj.m.mzs.(obj.contacts.(cName).mz1Name).zi;

            % initialize net heat flow [W]
            y = 0;

            % loop over contact edges
            for i = idx(:)'

                % determine heat flow direction
                if obj.m.edges(i,3) == zi
                    y = y + obj.results.qe(i);
                else
                    y = y - obj.results.qe(i);
                end

            end

        end

        function evalTn(obj)
            obj.results.Tn = emdlab_mex_solvers_ts2d_evalTn(obj.results.T, obj.m.getCenterOfElements, obj.m.nodes, [obj.m.cl,size(obj.m.cl,2)*ones(obj.m.Ne,1)]);
        end

        function evalTn_mfile(obj)

            obj.results.Tn = zeros(obj.m.Nn,1);
            ec = obj.m.getCenterOfElements;
            denum = zeros(obj.m.Nn,1);

            % loop over elements
            for i = 1:obj.m.Ne
                for j = 1:obj.NR
                    pIndex = obj.m.cl(i,j);
                    di = norm(ec(i,:) - obj.m.nodes(pIndex,:));
                    obj.results.Tn(pIndex) = obj.results.Tn(pIndex) + obj.results.T(i)/di;
                    denum(pIndex) = denum(pIndex) + 1/di;
                end
            end

            obj.results.Tn = obj.results.Tn ./ denum;

            %             % apply excitation conditions
            %             exNames = obj.getExcitationNames;
            %             for i = 1:numel(exNames)
            %                 exptr = obj.excitations.(exNames(i));
            %                 if strcmpi(exptr.type,'fixed-temperature')
            %                     for j = reshape(exptr.idx, 1, [])
            %                         if isa(exptr.value, 'function_handle')
            %                             pts = obj.m.nodes(obj.m.edges(j,1:2),:);
            %                             obj.results.Tn(obj.m.edges(j,1)) = exptr.value(pts(1,1),pts(1,2));
            %                             obj.results.Tn(obj.m.edges(j,2)) = exptr.value(pts(2,1),pts(2,2));
            %                         else
            %                             obj.results.Tn(obj.m.edges(j,1:2)) = exptr.value;
            %                         end
            %                     end
            %                 end
            %             end

        end

        function evalTSmooth(obj)

            gea_tmp = repmat(obj.m.gea,obj.NR,1);
            index = obj.m.cl';
            obj.results.Tsmooth = full(diag(sparse(index, index, repmat(obj.results.T',obj.NR,1) .* gea_tmp)) ./ ...
                diag(sparse(index, index, gea_tmp)));

            % apply excitation conditions
            exNames = obj.getExcitationNames;
            for i = 1:numel(exNames)
                exptr = obj.excitations.(exNames(i));
                if strcmpi(exptr.type,'fixed-temperature')
                    for j = reshape(exptr.idx, 1, [])
                        if isa(exptr.value, 'function_handle')
                            pts = obj.m.nodes(obj.m.edges(j,1:2),:);
                            obj.results.Tsmooth(obj.m.edges(j,1)) = exptr.value(pts(1,1),pts(1,2));
                            obj.results.Tsmooth(obj.m.edges(j,2)) = exptr.value(pts(2,1),pts(2,2));
                        else
                            obj.results.Tsmooth(obj.m.edges(j,1:2)) = exptr.value;
                        end
                    end
                end
            end

        end

        %% Excitation Definitions
        function addFixedTemperatureBC(obj, exName, idx, value)

            if isempty(idx), error('Empty edge indices.'); end

            exName = obj.checkExcitationNonExistence(exName);
            obj.excitations.(exName).type = 'fixed-temperature';
            obj.excitations.(exName).idx = idx;
            obj.excitations.(exName).value = value;

        end

        function addConvectionBC(obj, exName, idx, hValue, Tinf)

            if isempty(idx), error('Empty edge indices.'); end

            exName = obj.checkExcitationNonExistence(exName);
            obj.excitations.(exName).type = 'convection';
            obj.excitations.(exName).idx = idx;
            obj.excitations.(exName).hValue = hValue;
            obj.excitations.(exName).Tinf = Tinf;

        end

        function addRadiationBC(obj, exName, idx, eValue, Tsurr)

            if isempty(idx), error('Empty edge indices.'); end

            exName = obj.checkExcitationNonExistence(exName);
            obj.excitations.(exName).type = 'radiation';
            obj.excitations.(exName).idx = idx;
            obj.excitations.(exName).eValue = eValue;
            obj.excitations.(exName).Tsurr = Tsurr;

        end

        function addHeatFluxBC(obj, exName, idx, value)

            if isempty(idx), error('Empty edge indices.'); end

            exName = obj.checkExcitationNonExistence(exName);
            obj.excitations.(exName).type = 'heat-flux';
            obj.excitations.(exName).idx = idx;
            obj.excitations.(exName).value = value;

        end

        function addHeatFlowBC(obj, exName, idx, value)

            if isempty(idx), error('Empty edge indices.'); end

            exName = obj.checkExcitationNonExistence(exName);
            obj.excitations.(exName).type = 'heat-flux';
            obj.excitations.(exName).idx = idx;
            area = sum(obj.m.edgeLength(idx)) * obj.getDepth * obj.units.k_length;
            obj.excitations.(exName).value = value/area;

        end

        function addInternalHeatSource(obj, exName, mzName, value, unit)

            exName = obj.checkExcitationNonExistence(exName);
            mzName = obj.m.checkMeshZoneExistence(mzName);
            obj.excitations.(exName).type = 'internal-heat-source';
            obj.excitations.(exName).mzName = mzName;

            z = obj.getDepth;
            um = obj.units.k_length;
            Area = sum(obj.m.gea(obj.m.ezi(:,obj.m.mzs.(mzName).zi))) * um^2;

            % set default unit
            if nargin < 5, unit = 'W'; end

            unit = lower(erase(unit, ' '));
            switch unit

                case 'w'
                    value = value/(z*Area);

                case {'w/m^3', 'w/m3', 'w/(m^3)'}
                otherwise
                    error('Unsupported unit type.');

            end

            obj.excitations.(exName).value = value;

        end

        %% Contacts
        function addContact(obj, cName, mz1Name, mz2Name, hValue)

            cName = obj.checkContactNonExistence(cName);
            mz1Name = obj.m.checkMeshZoneExistence(mz1Name);
            mz2Name = obj.m.checkMeshZoneExistence(mz2Name);
            obj.contacts.(cName).idx = obj.m.getEdgeIndicesOnContact(mz1Name,mz2Name);
            obj.contacts.(cName).mz1Name = mz1Name;
            obj.contacts.(cName).mz2Name = mz2Name;
            obj.contacts.(cName).hValue = hValue;

        end

        function area = getContactArea(obj, mz1Name, mz2Name)
            idx = obj.m.getEdgeIndicesOnContact(mz1Name,mz2Name);
            area = obj.getDepth * sum(obj.m.edgeLength(idx)) * obj.units.k_length;
        end

        %% Visualization Functions
        function varargout = plotAverageTemperature(obj, N, varargin)

            [f,ax] = emdlab_flib_fax(varargin{:});
            if nargin<2, N=10; end

            patch('faces', obj.m.cl, 'Vertices', obj.m.nodes, 'FaceVertexCData',obj.results.T, ...
                'FaceColor','flat', 'edgecolor', 'none');
            colormap(jet(N));
            cb = colorbar;
            cb.FontName = 'Verdana';
            cb.FontSize = 12;
            cb.Label.String = 'Average Temperature [C]';
            climits = clim;
            cb.Ticks = fix(linspace(climits(1), climits(2), 10)*100)/100;
            cb.Ticks(1) = cb.Ticks(1) + 0.01;

            index = obj.m.edges(:, 3) ~= obj.m.edges(:, 4);
            patch('Faces', obj.m.edges(index, [1, 2]), 'Vertices', obj.m.nodes, ...
                'FaceColor', 'none', 'EdgeColor', 'k', 'LineWidth', 1.2, 'parent', ax);

            zoom on;
            axis(ax, 'off');
            axis(ax, 'equal');
            set(ax, 'clipping', 'off');

            if nargout == 1, varargout{1} = f;
            elseif nargout == 2, varargout{1} = f; varargout{2} = ax;
            elseif nargout > 1, error('Too many output argument.');
            end

        end

        function varargout = plotMeshZoneAverageTemperature(obj, mzName, N, varargin)

            [f,ax] = obj.m.showwf;
            if nargin<3, N=10; end

            tmp = obj.m.cl(obj.m.ezi(:,obj.m.mzs.(mzName).zi),:);
            patch('faces', tmp, 'Vertices', obj.m.nodes, 'FaceVertexCData',obj.results.T(obj.m.ezi(:,obj.m.mzs.(mzName).zi)), ...
                'FaceColor','flat', 'edgecolor', 'none');
            colormap(jet(N));
            cb = colorbar;
            cb.FontName = 'Verdana';
            cb.FontSize = 12;
            cb.Label.String = 'Average Temperature [C]';
            climits = clim;
            cb.Ticks = fix(linspace(climits(1), climits(2), 10)*100)/100;
            cb.Ticks(1) = cb.Ticks(1) + 0.01;

            zoom on;
            axis(ax, 'off');
            axis(ax, 'equal');
            set(ax, 'clipping', 'off');

            if nargout == 1, varargout{1} = f;
            elseif nargout == 2, varargout{1} = f; varargout{2} = ax;
            elseif nargout > 1, error('Too many output argument.');
            end

        end

        function varargout = plotTemperature(obj, N, varargin)

            [f,ax] = emdlab_flib_fax(varargin{:});
            if nargin<2, N=10; end
            obj.evalTSmooth;

            patch('faces', obj.m.cl, 'Vertices', obj.m.nodes, 'FaceVertexCData', obj.results.Tsmooth, ...
                'FaceColor','interp', 'edgecolor', 'none');
            colormap(jet(N));
            cb = colorbar;
            cb.FontName = 'Verdana';
            cb.FontSize = 12;
            cb.Label.String = 'Temperature [C]';
            climits = clim;
            cb.Ticks = fix(linspace(climits(1), climits(2), 10)*100)/100;
            cb.Ticks(1) = cb.Ticks(1) + 0.01;

            index = obj.m.edges(:, 3) ~= obj.m.edges(:, 4);
            patch('Faces', obj.m.edges(index, [1, 2]), 'Vertices', obj.m.nodes, ...
                'FaceColor', 'none', 'EdgeColor', 'k', 'LineWidth', 1.2, 'parent', ax);

            zoom on;
            axis(ax, 'off');
            axis(ax, 'equal');
            set(ax, 'clipping', 'off');

            if nargout == 1, varargout{1} = f;
            elseif nargout == 2, varargout{1} = f; varargout{2} = ax;
            elseif nargout > 1, error('Too many output argument.');
            end

        end

        function varargout = plotMeshZoneTemperature(obj, mzName, N, varargin)

            [f,ax] = obj.m.showwf;
            if nargin<3, N=10; end

            tmp = obj.m.cl(obj.m.ezi(:,obj.m.mzs.(mzName).zi),:);
            patch('faces', tmp, 'Vertices', obj.m.nodes, 'FaceVertexCData',obj.results.Tn, ...
                'FaceColor','interp', 'edgecolor', 'none');
            colormap(jet(N));
            cb = colorbar;
            cb.FontName = 'Verdana';
            cb.FontSize = 12;
            cb.Label.String = 'Temperature [C]';
            clim([min(obj.results.Tn(obj.m.mzs.(mzName).l2g)), max(obj.results.Tn(obj.m.mzs.(mzName).l2g))]);
            climits = clim;
            cb.Ticks = fix(linspace(climits(1), climits(2), 10)*100)/100;
            cb.Ticks(1) = cb.Ticks(1) + 0.01;

            zoom on;
            axis(ax, 'off');
            axis(ax, 'equal');
            set(ax, 'clipping', 'off');

            if nargout == 1, varargout{1} = f;
            elseif nargout == 2, varargout{1} = f; varargout{2} = ax;
            elseif nargout > 1, error('Too many output argument.');
            end

        end

        function varargout = plotTemperatureTn(obj, N, varargin)

            [f,ax] = emdlab_flib_fax(varargin{:});
            if nargin<2, N=10; end
            obj.evalTn;

            patch('faces', obj.m.cl, 'Vertices', obj.m.nodes, 'FaceVertexCData', obj.results.Tn, ...
                'FaceColor','interp', 'edgecolor', 'none');
            colormap(jet(N));
            cb = colorbar;
            cb.FontName = 'Verdana';
            cb.FontSize = 12;
            cb.Label.String = 'Temperature [C]';
            climits = clim;
            cb.Ticks = fix(linspace(climits(1), climits(2), 10)*100)/100;
            cb.Ticks(1) = cb.Ticks(1) + 0.01;

            index = obj.m.edges(:, 3) ~= obj.m.edges(:, 4);
            patch('Faces', obj.m.edges(index, [1, 2]), 'Vertices', obj.m.nodes, ...
                'FaceColor', 'none', 'EdgeColor', 'k', 'LineWidth', 1.2, 'parent', ax);

            zoom on;
            axis(ax, 'off');
            axis(ax, 'equal');
            set(ax, 'clipping', 'off');

            if nargout == 1, varargout{1} = f;
            elseif nargout == 2, varargout{1} = f; varargout{2} = ax;
            elseif nargout > 1, error('Too many output argument.');
            end

        end

        function y = getAverageTemperature(obj)
            y = obj.m.gea * obj.results.T / sum(obj.m.gea);
        end

        function y = getMeshZoneTemperature(obj, mzName)
            idx = obj.m.ezi(:,obj.m.mzs.(mzName).zi);
            y = [min(obj.results.T(idx)), max(obj.results.T(idx)), obj.m.gea(idx)*obj.results.T(idx)/sum(obj.m.gea(idx))];
        end

        function showContact(obj, varargin)

            if numel(varargin) == 1
                cName = obj.checkContactExistence(varargin{1});
                idx = obj.contacts.(cName).idx;
            elseif numel(varargin) == 2
                mz1Name = obj.m.checkMeshZoneExistence(varargin{1});
                mz2Name = obj.m.checkMeshZoneExistence(varargin{2});
                idx = obj.m.getEdgeIndicesOnContact(mz1Name, mz2Name);
            else
                error('Wrong inputs.');
            end

            obj.m.showEdges(idx);

        end

        function varargout = plotThermalNetwork(obj, varargin)

            % create figure and axes
            [f,ax] = emdlab_flib_fax(varargin{:});

            % get mesh zone names
            mzNames = obj.m.getMeshZoneNames;

            % initialize element colors
            ecolor = zeros(obj.m.Ne,3);

            % assign element colors
            for i = 1:obj.m.Nmzs

                % mesh zone pointer
                mzptr = obj.m.mzs.(mzNames{i});

                % element indices
                idx = obj.m.ezi(:,mzptr.zi);

                % assign mesh zone color
                ecolor(idx,1) = mzptr.color(1);
                ecolor(idx,2) = mzptr.color(2);
                ecolor(idx,3) = mzptr.color(3);

            end

            % get element and edge centers
            elementCenter = obj.m.getCenterOfElements;
            edgeCenter = obj.m.getCenterOfEdges;

            % calculate thermal network interface points
            for i = 1:size(obj.m.edges,1)

                % skip boundary edges
                if obj.m.bedges(i)
                    continue;
                end

                % neighboring element centers
                Ci = elementCenter(obj.m.edges(i,5),:);
                Cj = elementCenter(obj.m.edges(i,7),:);

                % edge center and normal vector
                F = edgeCenter(i,:);
                n = obj.m.nEdges(i,:);

                % direction between element centers
                d = Cj - Ci;

                % intersection with the edge line
                if abs(dot(d,n)) > eps*norm(d)
                    t = dot(F-Ci,n)/dot(d,n);
                    edgeCenter(i,:) = Ci + t*d;
                end

            end

            % construct thermal network points
            P = [elementCenter; edgeCenter];

            % construct thermal network connectivity
            cl1_tmp = repmat(1:obj.m.Ne,obj.NR,1);
            cl2_tmp = abs(obj.m.elements(:,1:obj.NR))';

            % exclude unused edges in mixed meshes
            idx = cl2_tmp(:) ~= 0;

            cl = [cl1_tmp(idx),cl2_tmp(idx)+obj.m.Ne];

            % prepare element connectivity
            cl3_tmp = double(obj.m.cl(:,1:obj.NR));
            cl3_tmp(cl3_tmp == 0) = NaN;

            % plot mesh elements
            patch('Faces',cl3_tmp, ...
                'Vertices',obj.m.nodes, ...
                'FaceColor','flat', ...
                'FaceVertexCData',ecolor, ...
                'FaceAlpha',1, ...
                'EdgeColor','k', ...
                'LineWidth',1, ...
                'Parent',ax);

            % thermal resistor graphical parameters
            leadFrac = 0.15;
            amp = 0.08;
            nzig = 6;

            % normalized zigzag coordinates
            xzig = linspace(leadFrac,1-leadFrac,2*nzig+1);
            yzig = zeros(size(xzig));

            yzig(2:2:end-1) = amp;
            yzig(3:2:end-1) = -amp;

            % normalized resistor coordinates
            xloc = [0,xzig,1];
            yloc = [0,yzig,0];

            % get start and end points of resistors
            p1 = P(cl(:,1),:);
            p2 = P(cl(:,2),:);

            % calculate direction vectors
            d = p2 - p1;

            % calculate resistor lengths
            L = sqrt(sum(d.^2,2));

            % exclude zero-length resistors
            idx = L > 0;

            p1 = p1(idx,:);
            d = d(idx,:);

            % transform local resistor coordinates to global coordinates
            Xall = p1(:,1) + d(:,1)*xloc - d(:,2)*yloc;
            Yall = p1(:,2) + d(:,2)*xloc + d(:,1)*yloc;

            % separate individual resistors
            Xall(:,end+1) = NaN;
            Yall(:,end+1) = NaN;

            % reshape coordinates into column vectors
            Xall = reshape(Xall.',[],1);
            Yall = reshape(Yall.',[],1);

            % plot thermal resistors
            line('XData',Xall, ...
                'YData',Yall, ...
                'Color','b', ...
                'LineWidth',0.5, ...
                'Parent',ax);

            % configure axes
            zoom(f,'on');
            axis(ax,'off');
            axis(ax,'equal');
            set(ax,'Clipping','off');

            % return figure and axes handles
            if nargout == 1
                varargout{1} = f;
            elseif nargout == 2
                varargout{1} = f;
                varargout{2} = ax;
            elseif nargout > 2
                error('Too many output arguments.');
            end

        end

    end

    methods (Access=private)

        function exName = checkExcitationExistence(obj, exName)

            if ~isfield(obj.excitations, exName)
                throw(MException('', ['Excitation with name [', exName, '] does not exist.']));
            end

        end

        function exName = checkExcitationNonExistence(obj, exName)

            if isfield(obj.excitations, exName)
                throw(MException('', ['Another excitation with name [', exName, '] already exist.']));
            end

        end

        function exNames = getExcitationNames(obj)
            exNames = string(fieldnames(obj.excitations))';
        end

        function cName = checkContactExistence(obj, cName)

            if ~isfield(obj.contacts, cName)
                throw(MException('', ['Contatct with name [', cName, '] does not exist.']));
            end

        end

        function cName = checkContactNonExistence(obj, cName)

            if isfield(obj.contacts, cName)
                throw(MException('', ['Another contacts with name [', cName, '] already exist.']));
            end

        end

        function cNames = getContactsNames(obj)
            cNames = string(fieldnames(obj.contacts))';
        end

        function [indexI,indexJ,value,sourceVector] = buildGMatrixSVector(obj, resistances)

            indexI = zeros(obj.m.Ne,obj.NR+1);
            indexJ = zeros(obj.m.Ne,obj.NR+1);
            value = zeros(obj.m.Ne,obj.NR+1);
            sourceVector = zeros(obj.m.Ne,1);
            Rp = zeros(1,obj.NR);
            idx = 1:obj.NR;

            % loop over elements to construct G_matrix
            for i = 1:obj.m.Ne

                % constructing i-th row
                indexI(i,:) = i;

                % conductance between cell P and j-th nb
                for j = 1:obj.NR

                    % index of j-th neighbor
                    nbIndex = obj.m.nbs(i,j);

                    if nbIndex
                        Rp(j) = resistances(i,j) + resistances(nbIndex,idx(abs(obj.m.elements(nbIndex,1:obj.NR)) == (abs(obj.m.elements(i,j)))));
                        indexJ(i,j+1) = nbIndex;
                        value(i,j+1) = -1/Rp(j);
                    else
                        Rp(j) = inf;
                        indexJ(i,j+1) = i;
                    end

                end

                indexJ(i,1) = i;
                value(i,1) = sum(1 ./ Rp);

            end

        end

        function [value, sourceVector] = applyFixedTemperatureBC(obj, idx, value, sourceVector, resistances, TValue)

            if iscolumn(idx), idx = idx'; end
            edgeCenters = obj.m.getCenterOfEdges;

            for index = idx

                if isa(TValue,'function_handle')
                    tvbc = TValue(edgeCenters(index,1),edgeCenters(index,2));
                else
                    tvbc = TValue;
                end

                if obj.m.edges(index,5)

                    eIndex = obj.m.edges(index,5);
                    value(eIndex,1) = value(eIndex,1) + 1/resistances(eIndex,obj.m.edges(index,6));
                    sourceVector(eIndex) = sourceVector(eIndex) + tvbc/resistances(eIndex,obj.m.edges(index,6));

                else

                    eIndex = obj.m.edges(index,7);
                    value(eIndex,1) = value(eIndex,1) + 1/resistances(eIndex,obj.m.edges(index,8));
                    sourceVector(eIndex) = sourceVector(eIndex) + tvbc/resistances(eIndex,obj.m.edges(index,8));

                end

            end

        end

        function [value, sourceVector] = applyConvectionBC(obj, idx, value, sourceVector, resistances, Tinf, HValue)

            if iscolumn(idx), idx = idx'; end
            edgeCenters = obj.m.getCenterOfEdges;
            z = obj.getDepth;
            um = obj.units.k_length;

            for index = idx

                if isa(HValue,'function_handle')
                    hvbc = HValue(edgeCenters(index,1),edgeCenters(index,2));
                else
                    hvbc = HValue;
                end

                if obj.m.edges(index,5)

                    eIndex = obj.m.edges(index,5);
                    if ismember(obj.m.edges(index,6),[1,3])
                        Gconv = 1/(resistances(eIndex,1)/2 + 1/(hvbc*z*um*obj.m.el(eIndex,obj.m.edges(index,6))));
                    else
                        Gconv = 1/(resistances(eIndex,2)/2 + 1/(hvbc*z*um*obj.m.el(eIndex,obj.m.edges(index,6))));
                    end

                else

                    eIndex = obj.m.edges(index,7);
                    if ismember(obj.m.edges(index,8),[1,3])
                        Gconv = 1/(resistances(eIndex,1)/2 + 1/(hvbc*z*um*obj.m.el(eIndex,obj.m.edges(index,8))));
                    else
                        Gconv = 1/(resistances(eIndex,2)/2 + 1/(hvbc*z*um*obj.m.el(eIndex,obj.m.edges(index,8))));
                    end

                end

                value(eIndex,1) = value(eIndex,1) + Gconv;
                sourceVector(eIndex) = sourceVector(eIndex)  + Tinf*Gconv;

            end

        end

        function sourceVector = applyHeatFluxBC(obj, idx, sourceVector, HFValue)

            if iscolumn(idx), idx = idx'; end
            edgeCenters = obj.m.getCenterOfEdges;
            z = obj.getDepth;
            um = obj.units.k_length;

            for index = idx

                if isa(HFValue,'function_handle')
                    hfbc = HFValue(edgeCenters(index,1),edgeCenters(index,2));
                else
                    hfbc = HFValue;
                end

                if obj.m.edges(index,5)

                    eIndex = obj.m.edges(index,5);
                    sourceVector(eIndex) = sourceVector(eIndex) + hfbc*obj.m.el(eIndex,obj.m.edges(index,6))*um*z;

                else

                    eIndex = obj.m.edges(index,7);
                    sourceVector(eIndex) = sourceVector(eIndex) + hfbc*obj.m.el(eIndex,obj.m.edges(index,8))*um*z;

                end

            end

        end

        function sourceVector = applyIHG(obj, mzName, sourceVector, IHGValue)

            idx = 1:obj.m.Ne;
            idx = idx(obj.m.ezi(:,obj.m.mzs.(mzName).zi));
            z = obj.getDepth;
            um = obj.units.k_length;

            for index = idx

                if isa(IHGValue,'function_handle')
                    ihgbc = IHGValue(edgeCenters(index,1),edgeCenters(index,2));
                else
                    ihgbc = IHGValue;
                end

                sourceVector(index) = sourceVector(index) + ihgbc * obj.m.gea(index) * z * um^2;

            end

        end

        function gMatrix = applyContact(obj, idx, gMatrix, hValue)

            if iscolumn(idx), idx = idx'; end
            edgeCenters = obj.m.getCenterOfEdges;
            z = obj.getDepth;
            um = obj.units.k_length;

            for index = idx

                % index of left element
                i = obj.m.edges(index,5);

                % index of right element
                j = obj.m.edges(index,7);

                % length of contact edge
                el = obj.m.el(i,obj.m.edges(index,6));

                % area of contact edge
                A = el*z*um;

                if isa(hValue,'function_handle')
                    h = hValue(edgeCenters(index,1),edgeCenters(index,2));
                else
                    h = hValue;
                end

                Rc = 1/(h*A);
                Rij_old = -1/gMatrix(i,obj.m.edges(index,6) + 1);
                Rij_new = Rij_old + Rc;
                gMatrix(i,1) = gMatrix(i,1) - 1/Rij_old + 1/Rij_new;
                gMatrix(j,1) = gMatrix(j,1) - 1/Rij_old + 1/Rij_new;
                gMatrix(i,obj.m.edges(index,6) + 1) = -1/Rij_new;
                gMatrix(j,obj.m.edges(index,8) + 1) = -1/Rij_new;

            end

        end

    end

end