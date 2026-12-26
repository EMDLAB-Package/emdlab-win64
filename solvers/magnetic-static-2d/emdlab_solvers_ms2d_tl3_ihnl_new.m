% =========================================================================
% EMDLAB: Electrical Machines Design Laboratory
% =========================================================================
% Two-Dimensional Nonlinear Magneto-Static Finite Element Solver
% =========================================================================
%
% Description:
%   This class implements a two-dimensional magneto-static finite element
%   solver for the electromagnetic analysis of electrical machines and
%   other electromagnetic devices containing linear and nonlinear
%   isotropic magnetic materials.
%
%   The governing equations are formulated in terms of the axial component
%   of the magnetic vector potential (Az) and discretized using first-order
%   triangular Lagrange finite elements.
%
%   The resulting nonlinear system of algebraic equations is solved using
%   the Newton-Raphson method with configurable relaxation factors and
%   convergence criteria.
%
% Finite element formulation:
%   - Spatial dimension       : Two-dimensional (Cartesian coordinates)
%   - Analysis type           : Magneto-static
%   - State variable          : Magnetic vector potential (Az)
%   - Element geometry        : Triangular
%   - Element family          : Lagrange
%   - Interpolation order     : First order (linear)
%   - Number of nodes         : 3 per element
%   - Degrees of freedom      : 1 per node
%
% Material properties:
%   - Isotropic magnetic permeability
%   - Homogeneous material properties within each material region
%   - Linear and nonlinear magnetic constitutive relationships
%
% Supported excitations:
%   - Electric current density
%   - Total electric current
%   - Current-excited coils
%   - Permanent magnet magnetization
%
% Supported boundary conditions:
%   - Homogeneous and nonhomogeneous Dirichlet
%   - Homogeneous Neumann (natural boundary condition)
%   - Periodic
%   - Anti-periodic
%
% Nonlinear solution procedure:
%   - Newton-Raphson iterative method
%   - Fixed and adaptive relaxation factors
%   - Configurable initial solution
%   - Relative magnetic vector potential change
%   - Relative magnetic energy change
%   - Relative equation residual
%
% Post-processing:
%   - Magnetic vector potential
%   - Magnetic flux density
%   - Magnetic field intensity
%   - Magnetic energy and co-energy
%   - Solver convergence and computational performance
%
% =========================================================================

classdef emdlab_solvers_ms2d_tl3_ihnl_new < handle & emdlab_solvers_ms2d_tlcp

    methods

        % -------------------------------------------------------------------------
        % Constructor
        % -------------------------------------------------------------------------
        % Initialize the two-dimensional nonlinear magneto-static solver for
        % isotropic materials using first-order triangular Lagrange elements.
        %
        % The nonlinear system of finite element equations is solved using the
        % Newton-Raphson method.
        %
        % Input:
        %   m   : Two-dimensional finite element mesh object.
        %
        % Output:
        %   obj : Initialized magneto-static solver object.
        % -------------------------------------------------------------------------
        function obj = emdlab_solvers_ms2d_tl3_ihnl_new(m)

            % ---------------------------------------------------------------------
            % Initialize mesh data
            % ---------------------------------------------------------------------

            % Generate the global mesh data required by the finite element solver
            m.ggmesh;

            % Store the mesh object
            obj.m = m;

            % ---------------------------------------------------------------------
            % Default solver settings
            % ---------------------------------------------------------------------

            % Maximum number of Newton-Raphson iterations
            obj.solverSettings.maxIteration = 100;

            % Convergence tolerance for the relative change in the magnetic
            % vector potential between two successive iterations
            obj.solverSettings.relativeError = 1e-8;

            % Convergence tolerance for the relative change in the total
            % magnetic energy between two successive iterations
            obj.solverSettings.relativeEnergyResidual = 1e-3;

            % Convergence tolerance for the relative residual of the
            % nonlinear finite element equations
            obj.solverSettings.relativeResidual = 1e-8;

            % ---------------------------------------------------------------------
            % Initial solution settings
            % ---------------------------------------------------------------------

            % Initial relative magnetic permeability assigned to nonlinear
            % magnetic materials when calculating the initial linear solution
            obj.solverSettings.initialRelativePermeability = 500;

            % Method used to obtain the initial magnetic vector potential
            %
            % 'linear'   : Calculate an initial linear finite element solution
            % 'zero'     : Initialize the independent unknowns to zero
            % 'previous' : Use the previously converged solution
            obj.solverSettings.initialGuessMethod = 'linear';

            % ---------------------------------------------------------------------
            % Newton-Raphson relaxation settings
            % ---------------------------------------------------------------------

            % Initial relaxation factor applied to the Newton-Raphson correction
            obj.solverSettings.initialRelaxationFactor = 0.7;

            % Minimum allowable relaxation factor
            obj.solverSettings.minRelaxationFactor = 0.1;

            % Maximum allowable relaxation factor
            obj.solverSettings.maxRelaxationFactor = 1.0;

            % Enable or disable automatic adjustment of the relaxation factor
            % during the nonlinear solution procedure
            obj.solverSettings.adaptiveRelaxation = true;

            % ---------------------------------------------------------------------
            % Initialize mesh zone properties
            % ---------------------------------------------------------------------

            % Retrieve the names of all mesh zones
            mzNames = fieldnames(obj.m.mzs);

            % Assign the default electromagnetic properties to each mesh zone
            for i = 1:numel(mzNames)

                obj.setdp(mzNames{i});

            end

        end

        % -------------------------------------------------------------------------
        % Set the relative error tolerance
        % -------------------------------------------------------------------------
        % Specify the convergence tolerance for the relative change in the magnetic
        % vector potential during the Newton-Raphson solution procedure.
        %
        % The relative error is calculated using the Euclidean norm of the
        % magnetic vector potential correction normalized by the Euclidean norm
        % of the updated magnetic vector potential.
        %
        % Input:
        %   relativeError : Relative error tolerance (dimensionless).
        %                   Must be a finite, positive real scalar.
        %
        % Default value:
        %   relativeError = 1e-8
        %
        % Example:
        %   s.setSolverRelativeError(1e-6);
        % -------------------------------------------------------------------------
        function setSolverRelativeError(obj, relativeError)

            % Input argument validation
            arguments
                obj (1,1) emdlab_solvers_ms2d_tl3_ihnl_new
                relativeError (1,1) double ...
                    {mustBeReal, mustBeFinite, mustBePositive}
            end

            % Update the relative error tolerance
            obj.solverSettings.relativeError = relativeError;

        end

        % -------------------------------------------------------------------------
        % Set the relative magnetic energy residual tolerance
        % -------------------------------------------------------------------------
        % Specify the convergence tolerance for the relative change in the total
        % magnetic energy between two successive Newton-Raphson iterations.
        %
        % The relative energy residual is calculated as the absolute difference
        % between the total magnetic energies of two successive iterations,
        % normalized by the absolute value of the current total magnetic energy.
        %
        % Input:
        %   relativeEnergyResidual : Relative energy residual tolerance
        %                            (dimensionless).
        %                            Must be a finite, positive real scalar.
        %
        % Default value:
        %   relativeEnergyResidual = 1e-3
        %
        % Example:
        %   s.setSolverRelativeEnergyResidual(1e-5);
        % -------------------------------------------------------------------------
        function setSolverRelativeEnergyResidual(obj, relativeEnergyResidual)

            % Input argument validation
            arguments
                obj (1,1) emdlab_solvers_ms2d_tl3_ihnl_new
                relativeEnergyResidual (1,1) double ...
                    {mustBeReal, mustBeFinite, mustBePositive}
            end

            % Update the relative magnetic energy residual tolerance
            obj.solverSettings.relativeEnergyResidual = relativeEnergyResidual;

        end

        % -------------------------------------------------------------------------
        % Set the relative equation residual tolerance
        % -------------------------------------------------------------------------
        % Specify the convergence tolerance for the relative residual of the
        % nonlinear finite element equations during the Newton-Raphson solution
        % procedure.
        %
        % The equation residual represents the imbalance between the applied
        % magnetic excitation and the internal magnetic response of the system.
        %
        % Input:
        %   relativeResidual : Relative equation residual tolerance
        %                      (dimensionless).
        %                      Must be a finite, positive real scalar.
        %
        % Default value:
        %   relativeResidual = 1e-8
        %
        % Example:
        %   s.setSolverRelativeResidual(1e-6);
        % -------------------------------------------------------------------------
        function setSolverRelativeResidual(obj, relativeResidual)

            % Input argument validation
            arguments
                obj (1,1) emdlab_solvers_ms2d_tl3_ihnl_new
                relativeResidual (1,1) double ...
                    {mustBeReal, mustBeFinite, mustBePositive}
            end

            % Update the relative equation residual tolerance
            obj.solverSettings.relativeResidual = relativeResidual;

        end

        % -------------------------------------------------------------------------
        % Set the initial relative magnetic permeability
        % -------------------------------------------------------------------------
        % Specify the initial relative magnetic permeability assigned to nonlinear
        % magnetic materials when calculating the initial linear solution.
        %
        % This parameter determines the initial magnetic reluctivity of nonlinear
        % materials before starting the Newton-Raphson solution procedure.
        %
        % Input:
        %   initialRelativePermeability : Initial relative magnetic permeability
        %                                 (dimensionless).
        %                                 Must be a finite, positive real scalar.
        %
        % Default value:
        %   initialRelativePermeability = 500
        %
        % Example:
        %   s.setSolverInitialRelativePermeability(1000);
        % -------------------------------------------------------------------------
        function setSolverInitialRelativePermeability(obj, initialRelativePermeability)

            % Input argument validation
            arguments
                obj (1,1) emdlab_solvers_ms2d_tl3_ihnl_new
                initialRelativePermeability (1,1) double ...
                    {mustBeReal, mustBeFinite, mustBePositive}
            end

            % Update the initial relative magnetic permeability
            obj.solverSettings.initialRelativePermeability = ...
                initialRelativePermeability;

        end

        % -------------------------------------------------------------------------
        % Set the initial guess method
        % -------------------------------------------------------------------------
        % Specify the method used to initialize the magnetic vector potential
        % before starting the Newton-Raphson solution procedure.
        %
        % Available methods:
        %   'linear'   : Calculate an initial linear finite element solution
        %                using the initial relative magnetic permeability.
        %
        %   'zero'     : Initialize the independent magnetic vector potential
        %                unknowns to zero.
        %
        %   'previous' : Use the previously converged magnetic vector potential
        %                as the initial guess for the current solution.
        %
        % Input:
        %   initialGuessMethod : Initial solution calculation method.
        %
        % Default value:
        %   initialGuessMethod = 'linear'
        %
        % Example:
        %   s.setSolverInitialGuessMethod('previous');
        % -------------------------------------------------------------------------
        function setSolverInitialGuessMethod(obj, initialGuessMethod)

            % Input argument validation
            arguments
                obj (1,1) emdlab_solvers_ms2d_tl3_ihnl_new
                initialGuessMethod (1,1) string ...
                    {mustBeMember(initialGuessMethod, ...
                    ["linear", "zero", "previous"])}
            end

            % Update the initial guess method
            obj.solverSettings.initialGuessMethod = char(initialGuessMethod);

        end

        % -------------------------------------------------------------------------
        % Set the initial Newton-Raphson relaxation factor
        % -------------------------------------------------------------------------
        % Specify the relaxation factor applied to the magnetic vector potential
        % correction at the beginning of the nonlinear solution procedure.
        %
        % When adaptive relaxation is disabled, this factor remains constant
        % throughout the Newton-Raphson iterations.
        %
        % Input:
        %   initialRelaxationFactor : Initial relaxation factor (dimensionless).
        %                             Must be within the specified minimum and
        %                             maximum relaxation factors.
        %
        % Default value:
        %   initialRelaxationFactor = 0.7
        %
        % Example:
        %   s.setSolverInitialRelaxationFactor(0.8);
        % -------------------------------------------------------------------------
        function setSolverInitialRelaxationFactor(obj, initialRelaxationFactor)

            % Input argument validation
            arguments
                obj (1,1) emdlab_solvers_ms2d_tl3_ihnl_new
                initialRelaxationFactor (1,1) double ...
                    {mustBeReal, mustBeFinite, mustBePositive, ...
                    mustBeLessThanOrEqual(initialRelaxationFactor, 1)}
            end

            % Check consistency with the relaxation factor limits
            if initialRelaxationFactor < obj.solverSettings.minRelaxationFactor || ...
                    initialRelaxationFactor > obj.solverSettings.maxRelaxationFactor

                error(['The initial relaxation factor must be between ', ...
                    'the minimum and maximum relaxation factors.']);

            end

            % Update the initial relaxation factor
            obj.solverSettings.initialRelaxationFactor = initialRelaxationFactor;

        end

        % -------------------------------------------------------------------------
        % Set the minimum Newton-Raphson relaxation factor
        % -------------------------------------------------------------------------
        % Specify the lower limit of the relaxation factor when adaptive
        % relaxation is enabled.
        %
        % This parameter prevents excessive reduction of the magnetic vector
        % potential correction during the nonlinear solution procedure.
        %
        % Input:
        %   minRelaxationFactor : Minimum relaxation factor (dimensionless).
        %                         Must be positive and less than or equal to
        %                         the initial relaxation factor.
        %
        % Default value:
        %   minRelaxationFactor = 0.1
        %
        % Example:
        %   s.setSolverMinRelaxationFactor(0.05);
        % -------------------------------------------------------------------------
        function setSolverMinRelaxationFactor(obj, minRelaxationFactor)

            % Input argument validation
            arguments
                obj (1,1) emdlab_solvers_ms2d_tl3_ihnl_new
                minRelaxationFactor (1,1) double ...
                    {mustBeReal, mustBeFinite, mustBePositive, ...
                    mustBeLessThanOrEqual(minRelaxationFactor, 1)}
            end

            % Check consistency with the initial relaxation factor
            if minRelaxationFactor > obj.solverSettings.initialRelaxationFactor

                error(['The minimum relaxation factor must be less than ', ...
                    'or equal to the initial relaxation factor.']);

            end

            % Update the minimum relaxation factor
            obj.solverSettings.minRelaxationFactor = minRelaxationFactor;

        end

        % -------------------------------------------------------------------------
        % Set the maximum Newton-Raphson relaxation factor
        % -------------------------------------------------------------------------
        % Specify the upper limit of the relaxation factor when adaptive
        % relaxation is enabled.
        %
        % A maximum relaxation factor of unity permits a full Newton-Raphson
        % correction without under-relaxation.
        %
        % Input:
        %   maxRelaxationFactor : Maximum relaxation factor (dimensionless).
        %                         Must be greater than or equal to the initial
        %                         relaxation factor and less than or equal to one.
        %
        % Default value:
        %   maxRelaxationFactor = 1.0
        %
        % Example:
        %   s.setSolverMaxRelaxationFactor(0.9);
        % -------------------------------------------------------------------------
        function setSolverMaxRelaxationFactor(obj, maxRelaxationFactor)

            % Input argument validation
            arguments
                obj (1,1) emdlab_solvers_ms2d_tl3_ihnl_new
                maxRelaxationFactor (1,1) double ...
                    {mustBeReal, mustBeFinite, mustBePositive, ...
                    mustBeLessThanOrEqual(maxRelaxationFactor, 1)}
            end

            % Check consistency with the initial relaxation factor
            if maxRelaxationFactor < obj.solverSettings.initialRelaxationFactor

                error(['The maximum relaxation factor must be greater than ', ...
                    'or equal to the initial relaxation factor.']);

            end

            % Update the maximum relaxation factor
            obj.solverSettings.maxRelaxationFactor = maxRelaxationFactor;

        end

        % -------------------------------------------------------------------------
        % Enable or disable adaptive Newton-Raphson relaxation
        % -------------------------------------------------------------------------
        % Enable or disable automatic adjustment of the relaxation factor
        % during the nonlinear solution procedure.
        %
        % When enabled, the relaxation factor is adjusted according to the
        % convergence behavior of the nonlinear solver within the specified
        % minimum and maximum limits.
        %
        % When disabled, the initial relaxation factor remains constant
        % throughout all Newton-Raphson iterations.
        %
        % Input:
        %   adaptiveRelaxation : Logical scalar.
        %                        true  : Enable adaptive relaxation.
        %                        false : Disable adaptive relaxation.
        %
        % Default value:
        %   adaptiveRelaxation = true
        %
        % Example:
        %   s.setSolverAdaptiveRelaxation(false);
        % -------------------------------------------------------------------------
        function setSolverAdaptiveRelaxation(obj, adaptiveRelaxation)

            % Input argument validation
            arguments
                obj (1,1) emdlab_solvers_ms2d_tl3_ihnl_new
                adaptiveRelaxation (1,1) logical
            end

            % Update the adaptive relaxation setting
            obj.solverSettings.adaptiveRelaxation = adaptiveRelaxation;

        end

        function setMonitor(obj, value)

            % value = true or false
            obj.monitorResiduals = value;

        end

        % -------------------------------------------------------------------------
        % Assign electromagnetic properties and excitation data to mesh elements
        % -------------------------------------------------------------------------
        % Initialize the element-dependent electromagnetic properties required
        % for the two-dimensional magneto-static finite element analysis.
        %
        % The following quantities are assigned to each triangular element:
        %
        %   - Magnetic reluctivity
        %   - Electric conductivity
        %   - Internal electric current density
        %   - X-component of permanent magnet magnetization
        %   - Y-component of permanent magnet magnetization
        %
        % For linear magnetic materials, the magnetic reluctivity is calculated
        % directly from the absolute magnetic permeability.
        %
        % For nonlinear magnetic materials, an initial magnetic reluctivity is
        % assigned using the specified initial relative magnetic permeability.
        % The magnetic reluctivity is subsequently updated during the
        % Newton-Raphson solution procedure.
        %
        % The internal electric current density can be specified through:
        %
        %   - Direct assignment of electric current density
        %   - Direct assignment of total electric current
        %   - Assignment of electric current to a defined coil
        %
        % Input:
        %   initialRelativePermeability : Initial relative magnetic permeability
        %                                 of nonlinear magnetic materials.
        %                                 Must be a finite, positive real scalar.
        %
        % Default value:
        %   obj.solverSettings.initialRelativePermeability
        %
        % Example:
        %   s.assignEdata();
        %   s.assignEdata(1000);
        % -------------------------------------------------------------------------
        function assignEdata(obj, initialRelativePermeability)

            % ---------------------------------------------------------------------
            % Input argument validation
            % ---------------------------------------------------------------------

            arguments
                obj (1,1) emdlab_solvers_ms2d_tl3_ihnl_new
                initialRelativePermeability (1,1) double ...
                    {mustBeReal, mustBeFinite, mustBePositive} = ...
                    obj.solverSettings.initialRelativePermeability
            end

            % ---------------------------------------------------------------------
            % Initialize solver states
            % ---------------------------------------------------------------------

            % Invalidate previously assigned element data
            obj.isElementDataAssigned = false;

            % Invalidate previously calculated results
            obj.isResultsValid = false;

            % ---------------------------------------------------------------------
            % Prepare mesh-dependent finite element data
            % ---------------------------------------------------------------------

            % Evaluate the element stiffness matrices, mass matrices and
            % excitation vectors for first-order triangular elements
            obj.m.evalKeMeFe_TL3;

            % Start measuring the element data initialization time
            timeHolder = obj.dispLine;

            % ---------------------------------------------------------------------
            % Initialize local variables
            % ---------------------------------------------------------------------

            % Total number of triangular elements
            Ne = obj.m.Ne;

            % Retrieve the names of all mesh zones
            mzNames = obj.m.getMeshZoneNames;

            % Unit conversion factors
            k_area = obj.units.k_length^2;
            k_current = obj.units.k_current;
            k_currentDensity = obj.units.k_currentDensity;

            % Initial magnetic reluctivity of nonlinear magnetic materials
            nuInitial = obj.pcts.nu0 / initialRelativePermeability;

            % ---------------------------------------------------------------------
            % Allocate memory for element-dependent electromagnetic properties
            % ---------------------------------------------------------------------

            % Magnetic reluctivity [m/H]
            obj.edata.MagneticReluctivity = zeros(1, Ne);

            % Electric conductivity [S/m]
            obj.edata.ElectricConductivity = zeros(1, Ne);

            % Internal electric current density [A/m^2]
            obj.edata.InternalCurrentDensity = zeros(1, Ne);

            % X-component of permanent magnet magnetization
            obj.edata.MagnetizationX = zeros(1, Ne);

            % Y-component of permanent magnet magnetization
            obj.edata.MagnetizationY = zeros(1, Ne);

            % Initially assume that all magnetic materials are linear
            obj.edata.areAllLinear = true;

            % ---------------------------------------------------------------------
            % Assign material properties and excitations to mesh elements
            % ---------------------------------------------------------------------

            % Loop over all mesh zones
            for i = 1:numel(mzNames)

                % Get the mesh zone pointer
                mzptr = obj.m.mzs.(mzNames{i});

                % Get the material pointer
                mtptr = obj.m.mts.(mzptr.material);

                % Get the element indices associated with the current mesh zone
                eidx = obj.m.ezi(:, mzptr.zi);

                % -----------------------------------------------------------------
                % Assign magnetic reluctivity
                % -----------------------------------------------------------------

                % Check the isotropic property of the magnetic material
                if ~mtptr.MagneticPermeability.isIsotropic

                    error('EMDLAB:NonIsotropicMaterial', ...
                        ['The material "%s" assigned to mesh zone "%s" ', ...
                        'is anisotropic. Please select an anisotropic solver.'], ...
                        mzptr.material, mzNames{i});

                end

                % Check the linearity of the magnetic material
                if mtptr.MagneticPermeability.isLinear

                    % Calculate the magnetic reluctivity of a linear material
                    obj.edata.MagneticReluctivity(eidx) = ...
                        1 / mtptr.MagneticPermeability.value;

                else

                    % Enable the nonlinear solution procedure
                    obj.edata.areAllLinear = false;

                    % Assign the initial magnetic reluctivity
                    obj.edata.MagneticReluctivity(eidx) = nuInitial;

                end

                % -----------------------------------------------------------------
                % Assign electric conductivity
                % -----------------------------------------------------------------

                obj.edata.ElectricConductivity(eidx) = ...
                    mtptr.ElectricConductivity.value;

                % -----------------------------------------------------------------
                % Assign internal electric current density
                % -----------------------------------------------------------------

                % Check whether the mesh zone is electrically excited
                if mzptr.props.isExcited

                    % Get the excitation data
                    excitation = mzptr.props.excitation;

                    % Determine the electric excitation type
                    switch excitation.type

                        case 'currentDensity'

                            % Convert the specified current density to A/m^2
                            obj.edata.InternalCurrentDensity(eidx) = ...
                                excitation.value * k_currentDensity;

                        case 'current'

                            % Calculate the cross-sectional area in m^2
                            area = mzptr.getArea * k_area;

                            % Check the cross-sectional area
                            if ~isfinite(area) || area <= 0

                                error('EMDLAB:InvalidMeshZoneArea', ...
                                    ['The cross-sectional area of mesh zone ', ...
                                    '"%s" must be finite and positive.'], ...
                                    mzNames{i});

                            end

                            % Calculate the uniformly distributed current density
                            obj.edata.InternalCurrentDensity(eidx) = ...
                                excitation.value * k_current / area;

                        otherwise

                            % Report an unsupported electric excitation type
                            error('EMDLAB:InvalidExcitationType', ...
                                ['Unsupported excitation type "%s" ', ...
                                'in mesh zone "%s".'], ...
                                excitation.type, mzNames{i});

                    end

                end

                % -----------------------------------------------------------------
                % Assign permanent magnet magnetization
                % -----------------------------------------------------------------

                % Check whether the mesh zone is magnetized
                if mzptr.props.isMagnetized

                    % Evaluate the magnetization vector at the center of
                    % each triangular element of the current mesh zone
                    M = mzptr.props.magnetization.getM( ...
                        mzptr.getCenterOfElements);

                    % Assign the X-component of magnetization
                    obj.edata.MagnetizationX(eidx) = M(:, 1).';

                    % Assign the Y-component of magnetization
                    obj.edata.MagnetizationY(eidx) = M(:, 2).';

                end

            end

            % ---------------------------------------------------------------------
            % Assign electric current density to coil arms
            % ---------------------------------------------------------------------

            % Retrieve the names of all defined coils
            coilNames = fieldnames(obj.coils);

            % Loop over all defined coils
            for i = 1:numel(coilNames)

                % Get the coil pointer
                cptr = obj.coils.(coilNames{i});

                % Convert the coil current to amperes
                Icoil = cptr.current * k_current;

                % Loop over all coil arms of the current coil
                for j = 1:cptr.NcoilArms

                    % Get the coil arm name
                    coilArmName = cptr.coilArms(j);

                    % Get the mesh zone pointer of the current coil arm
                    mzptr = obj.m.mzs.(coilArmName);

                    % Get the element indices associated with the coil arm
                    eidx = obj.m.ezi(:, mzptr.zi);

                    % Calculate the cross-sectional area of the coil arm in m^2
                    area = mzptr.getArea * k_area;

                    % Check the cross-sectional area of the coil arm
                    if ~isfinite(area) || area <= 0

                        error('EMDLAB:InvalidCoilArmArea', ...
                            ['The cross-sectional area of coil arm "%s" ', ...
                            'must be finite and positive.'], ...
                            coilArmName);

                    end

                    % Get the number of turns associated with the coil arm
                    Nturns = mzptr.props.turns;

                    % Get the current direction of the coil arm
                    direction = mzptr.props.direction;

                    % Calculate the equivalent uniform current density
                    % associated with the coil arm
                    Jcoil = direction * Nturns * Icoil / area;

                    % Assign the electric current density to all elements
                    % associated with the current coil arm
                    obj.edata.InternalCurrentDensity(eidx) = Jcoil;

                end

            end

            % ---------------------------------------------------------------------
            % Finalize element data initialization
            % ---------------------------------------------------------------------

            % Indicate successful assignment of element data
            obj.isElementDataAssigned = true;

            % Display initialization time
            obj.dispMessage( ...
                'Initialization of material and excitation data completed.', ...
                timeHolder);

        end

        % -------------------------------------------------------------------------
        % Solve the two-dimensional magneto-static finite element problem
        % -------------------------------------------------------------------------
        % Replace only the solve method inside the existing class methods block.
        %
        %   s.solve()       uses the configured initial relative permeability.
        %   s.solve(1000)   overrides it for the current call to assignEdata.
        %
        % The TL3 element matrices, source scaling, material polynomials and
        % emdlab_m2d_tl3_evalG follow the original EMDLAB formulation.
        % Periodic pairs must be independent after prescribed nodes are removed.
        % Use 'previous' only if the mesh retains the same physical node numbering.
        % -------------------------------------------------------------------------
        function solve(obj, varargin)

            % Save a converged starting field before assignEdata invalidates results.
            % Changing the excitation may already have cleared isResultsValid.
            solveTimer = tic;
            settings = obj.solverSettings;
            method = char(settings.initialGuessMethod);
            previousA = [];
            if strcmp(method,'previous') && ...
                    (obj.isResultsValid || (isstruct(obj.solverHistory) && ...
                    isfield(obj.solverHistory,'isConverged') && obj.solverHistory.isConverged))
                previousA = obj.results.A;
            end

            % An exception or an incomplete solve must never validate old results.
            obj.isResultsValid = false;
            obj.solverHistory.isConverged = false;
            obj.solverHistory.iterations = 0;
            obj.solverHistory.newtonIterations = 0;
            obj.solverHistory.exitMessage = 'Solution interrupted.';

            % Refresh element data and resolve the boundary node lists.
            obj.assignEdata(varargin{:});
            obj.bcs.updateAll;
            m = obj.m;
            b = obj.bcs;
            n = m.Nn;
            ne = m.Ne;
            L = obj.units.k_length;
            N = settings.maxIteration;
            alpha = settings.initialRelaxationFactor;
            alphaMin = settings.minRelaxationFactor;
            alphaMax = settings.maxRelaxationFactor;

            % ---------------------------------------------------------------------
            % Assemble the physical source vector and initial stiffness matrix
            % ---------------------------------------------------------------------
            timer = obj.dispLine;

            % Current density contributes an area term. Magnetization contributes
            % one power of length because the shape functions are differentiated.
            Fe = (m.mtcs.Fe .* obj.edata.InternalCurrentDensity) * L^2 + ...
                (m.mtcs.FeMx .* obj.edata.MagnetizationX + ...
                m.mtcs.FeMy .* obj.edata.MagnetizationY) * ...
                (L * obj.units.k_magnetisation);

            % Keep F0 intact. Contributions at a shared node are summed by sparse.
            nodes = m.cl.';
            F0 = sparse(double(nodes(:)),ones(3*ne,1),Fe(:),n,1);
            [ii,jj] = emdlab_flib_getij(3,1);
            I = double(m.cl(:,ii).');
            J = double(m.cl(:,jj).');
            K = sparse(I,J,m.mtcs.Ke .* obj.edata.MagneticReluctivity,n,n);
            obj.dispMessage('Stiffness matrix and source vector assembled.',timer);

            % ---------------------------------------------------------------------
            % Prepare boundary equations once for the initial and incremental solves
            % ---------------------------------------------------------------------
            % For each pair, A(slave) = signBC * A(master).
            % Use -1 for odd (anti-periodic) and +1 for even (periodic) symmetry.
            master = zeros(0,1);
            slave = zeros(0,1);
            signBC = zeros(0,1);
            if b.Nop
                master = double(b.mOP(:));
                slave = double(b.sOP(:));
                signBC = -ones(numel(master),1);
            end
            if b.Nep
                master = [master; double(b.mEP(:))];
                slave = [slave; double(b.sEP(:))];
                signBC = [signBC; ones(numel(b.mEP),1)];
            end

            % A periodic self-pair imposes no condition. An anti-periodic
            % self-pair prescribes zero potential at the symmetry center.
            same = master == slave;
            d = master(same & signBC < 0);
            values = zeros(numel(d),1);
            master(same) = [];
            slave(same) = [];
            signBC(same) = [];
            if b.Nd
                prescribed = double(b.vD(:));
                if isscalar(prescribed)
                    prescribed = repmat(prescribed,numel(b.iD),1);
                end
                d = [d; double(b.iD(:))];
                values = [values; prescribed];
            end

            % Propagate prescribed values across paired corners. Check conflicts
            % before eliminating rows, including duplicate Dirichlet assignments.
            A0 = zeros(n,1);
            fixed = false(n,1);
            A0(d) = values;
            fixed(d) = true;
            if any(~isfinite(values)) || any(A0(d) ~= values)
                error('EMDLAB:Dirichlet','Invalid or conflicting prescribed potentials.');
            end
            while any(fixed(master) | fixed(slave))
                k = find(fixed(master) | fixed(slave),1);
                u = master(k);
                v = slave(k);
                if fixed(u) && fixed(v)
                    if abs(A0(v)-signBC(k)*A0(u)) > 64*eps(max(abs(A0([u v]))))
                        error('EMDLAB:BoundaryConflict','Conflicting values at nodes %d and %d.',u,v);
                    end
                elseif fixed(u)
                    A0(v) = signBC(k)*A0(u);
                    fixed(v) = true;
                else
                    A0(u) = signBC(k)*A0(v);
                    fixed(u) = true;
                end
                master(k) = [];
                slave(k) = [];
                signBC(k) = [];
            end
            if numel(unique([master;slave])) ~= 2*numel(master)
                error('EMDLAB:BoundaryPairs','Free periodic pairs must be disjoint.');
            end

            % P combines equilibrium rows and removes prescribed and slave rows.
            % C inserts the original Dirichlet and signed periodic equations.
            d = find(fixed);
            free = ~fixed;
            free(slave) = false;
            rows = find(free);
            P = sparse([rows;master],[rows;slave], ...
                [ones(numel(rows),1);signBC],n,n);
            C = sparse([d;slave;slave],[d;slave;master], ...
                [ones(numel(d)+numel(slave),1);-signBC],n,n);

            % ---------------------------------------------------------------------
            % Initialize the magnetic vector potential
            % ---------------------------------------------------------------------
            fieldTimer = obj.dispLine;
            % The residual scale includes the effect of nonzero Dirichlet data.
            % Boundary equation rows are excluded from the equilibrium norm.
            F = P*F0;
            boundaryLoad = P*(K*A0);
            scale = max([norm(F),norm(boundaryLoad),realmin]);

            if ~any(F) && ~any(A0)
                method = 'zero';
            elseif obj.edata.areAllLinear
                method = 'linear';
            elseif strcmp(method,'previous') && (numel(previousA) ~= n || ...
                    ~isreal(previousA) || any(~isfinite(previousA(:))))
                method = 'linear';
            end

            switch method
                case 'linear'
                    % Solve the original row-constrained system using backslash.
                    A = full((P*K + C) \ (F + A0));
                case 'zero'
                    A = A0;
                case 'previous'
                    A = full(previousA(:));
                otherwise
                    error('EMDLAB:InitialGuess','Unknown initial guess method "%s".',method);
            end
            A(d) = A0(d);
            A(slave) = signBC .* A(master);
            if ~isreal(A) || any(~isfinite(A))
                error('EMDLAB:InitialField','Invalid initial solution. Check the mesh and boundary conditions.');
            end

            % Cache nonlinear material references for this solve only. Preserve
            % the original EMDLAB element selection, including logical masks.
            materials = cell(1,m.Nmts);
            indices = cell(1,m.Nmts);
            count = 0;
            if ~obj.edata.areAllLinear
                for i = 1:m.Nmts
                    mtptr = m.mts.(m.materialNames(i));
                    if ~mtptr.MagneticPermeability.isLinear
                        count = count+1;
                        materials{count} = mtptr;
                        indices{count} = m.emi(i,:);
                    end
                end
            end
            dnudB2 = zeros(1,ne);

            % ---------------------------------------------------------------------
            % Allocate solution history and prepare optional monitoring
            % ---------------------------------------------------------------------
            names = {'relativeError','relativeResidual','energyResidual', ...
                'totalEnergy','totalConergy','relaxationFactor','iterationTime'};
            h = struct();
            for i = 1:numel(names)
                h.(names{i}) = zeros(1,N);
            end
            h.initialGuessMethod = method;
            h.initialScale = 1;
            h.isConverged = false;
            h.exitMessage = 'Maximum number of Newton iterations reached.';
            curve = [];
            if obj.monitorResiduals && ~obj.edata.areAllLinear
                fig = figure('Name','EMDLAB magneto-static convergence');
                ax = axes('Parent',fig);
                set(ax,'YScale','log');
                grid(ax,'on');
                xlabel(ax,'Newton iteration');
                ylabel(ax,'Relative equation residual');
                curve = animatedline(ax,'Marker','o','LineWidth',1.2);
            end

            % ---------------------------------------------------------------------
            % Evaluate iteration zero and each subsequent Newton solution
            % ---------------------------------------------------------------------
            % The loop evaluates each field once. K, B, nu, residual and energy
            % always refer to the same A, including the last allowed iteration.
            obj.fprintf('Iter | Relative dA | Relative R | Relative dW | Alpha\n');
            for k = 0:N
                % Retry an invalid starting field with smaller free potentials.
                % Preserve Dirichlet values and the actual material polynomials.
                % Never alter accepted Newton steps or change a prescribed current.
                while true
                    obj.results.A = A;
                    obj.evalBe;
                    if obj.edata.areAllLinear
                        break
                    end

                    B2 = obj.results.Bxg.^2 + obj.results.Byg.^2;
                    for i = 1:count
                        mtptr = materials{i};
                        idx = indices{i};
                        x = B2(idx);
                        obj.edata.MagneticReluctivity(idx) = ppval(mtptr.vB2,x);
                        dnudB2(idx) = ppval(mtptr.dvdB2,x);
                    end
                    nu = obj.edata.MagneticReluctivity;
                    bad = find(~isfinite(nu) | real(nu)<=0 | imag(nu)~=0 | ...
                        ~isfinite(dnudB2) | imag(dnudB2)~=0,1);
                    if isempty(bad)
                        K = sparse(I,J,m.mtcs.Ke .* nu,n,n);
                        break
                    end
                    if k > 0 || h.initialScale == 0 || ~any(A-A0)
                        error('EMDLAB:MaterialData', ...
                            ['Invalid material data at iteration %d, element %d, ', ...
                            'B^2 = %.6g T^2. Check the B-H fit and initial permeability.'], ...
                            k,bad,B2(bad));
                    end
                    h.initialScale = h.initialScale/2;
                    if h.initialScale < 2^-12
                        h.initialScale = 0;
                        A = A0;
                    else
                        A = A0 + 0.5*(A-A0);
                    end
                end
                if k == 0 && h.initialScale < 1
                    warning('EMDLAB:InitialScale', ...
                        'Initial free potentials scaled by %.6g after invalid material data.',h.initialScale);
                end

                % Apply the row combination once to the physical imbalance.
                % Dirichlet and slave increments obey homogeneous constraints.
                R = P*(F0-K*A);
                relR = norm(R)/scale;
                [W,Wc] = obj.evalTotalEnergyCoenergy;
                if ~isreal([relR W Wc]) || any(~isfinite([relR W Wc]))
                    error('EMDLAB:NonfiniteState','Invalid residual or energy at iteration %d.',k);
                end

                if k == 0
                    h.initialEnergy = W;
                    h.initialCoenergy = Wc;
                    h.initialResidual = relR;
                    h.isConverged = relR <= settings.relativeResidual;
                    if obj.edata.areAllLinear && ~h.isConverged
                        h.exitMessage = 'Direct solution exceeds the relative residual tolerance.';
                    end
                else
                    % Use the applied change after relaxation. Protect both ratios
                    % against a zero denominator without adding a dimensional offset.
                    relA = norm(A-Aold)/max(norm(A),realmin);
                    relW = abs(W-Wold)/max([abs(W),abs(Wold),realmin]);
                    h.relativeError(k) = relA;
                    h.relativeResidual(k) = relR;
                    h.energyResidual(k) = relW;
                    h.totalEnergy(k) = W;
                    h.totalConergy(k) = Wc;
                    h.relaxationFactor(k) = alpha;
                    h.iterationTime(k) = toc(stepTimer);
                    obj.fprintf('%4d | %.3e | %.3e | %.3e | %.3f\n',k,relA,relR,relW,alpha);

                    if ~isempty(curve) && isgraphics(curve)
                        addpoints(curve,k,max(relR,realmin));
                        drawnow limitrate;
                    end

                    h.isConverged = relR <= settings.relativeResidual && ...
                        relA <= settings.relativeError && ...
                        relW <= settings.relativeEnergyResidual;
                end

                if h.isConverged || obj.edata.areAllLinear || k == N
                    break
                end

                % Deterministic damping for the NEXT correction. This is a bounded
                % heuristic, not a line search. Fixed mode keeps the initial alpha.
                if settings.adaptiveRelaxation && k > 0
                    if relR > 0.8*oldRelR
                        alpha = max(alphaMin,0.5*alpha);
                    elseif relR < 0.5*oldRelR
                        alpha = min(alphaMax,1.2*alpha);
                    end
                end

                % Assemble the original TL3 tangent and solve for the correction.
                stepTimer = tic;
                G = emdlab_m2d_tl3_evalG(m.cl,m.mtcs.Ke,m.JIT,A,dnudB2) / L^2;
                tangent = K + sparse(I,J,G,n,n);
                dA = full((P*tangent + C) \ R);
                clear tangent G
                Aold = A;
                Wold = W;
                oldRelR = relR;
                A = Aold + alpha*dA;
                A(d) = A0(d);
                A(slave) = signBC .* A(master);
                if ~isreal(A) || any(~isfinite(A))
                    error('EMDLAB:NewtonStep','Invalid vector potential after Newton step %d.',k+1);
                end
            end

            % ---------------------------------------------------------------------
            % Finalize the field and preserve the original plotting interface
            % ---------------------------------------------------------------------
            % Direct and initially converged solutions have one plot sample
            % and zero Newton updates. Keep the legacy spelling totalConergy.
            if k == 0
                h.totalEnergy(1) = W;
                h.totalConergy(1) = Wc;
                h.relativeResidual(1) = relR;
            end
            h.newtonIterations = k;
            h.iterations = max(1,k);
            for i = 1:numel(names)
                samples = h.(names{i});
                h.(names{i}) = samples(1:h.iterations);
            end
            h.totalCoenergy = h.totalConergy;
            if h.isConverged
                h.exitMessage = 'Converged.';
            end

            % The current element B and reluctivity were evaluated in the loop.
            obj.evalBn;
            obj.evalHe;
            obj.evalHn;
            h.solutionTime = toc(solveTimer);
            fields = fieldnames(h);
            for i = 1:numel(fields)
                obj.solverHistory.(fields{i}) = h.(fields{i});
            end
            obj.isResultsValid = h.isConverged;
            obj.dispMessage(sprintf('Newton iterations = %d. %s',k,h.exitMessage),fieldTimer);
            if ~h.isConverged
                warning('EMDLAB:Nonconvergence','%s Relative residual = %.3e.',h.exitMessage,relR);
            end

        end

        % -----------------------------------------------------------------
        % EMDLAB | 2-D magneto-static solver history and GUI
        % -----------------------------------------------------------------
        % Paste this entire section inside the existing public methods block
        % in place of the old history plots and gui method.
        %
        % Each plot accepts the same inputs as emdlab_flib_fax and returns
        % up to two handles. Examples:
        %   s.plotEnergy();
        %   [f,ax] = s.plotRelativeError();
        %   s.plotRelativeResidual(ax);
        %
        % The revised solve method stores the initial state separately.
        % Step zero represents the initial field or a direct solution.
        % Changes, damping factors and times exist only for Newton updates.

        % -----------------------------------------------------------------
        % Plot the relative change in the magnetic vector potential.
        % The stored error includes the applied relaxation factor.
        % -----------------------------------------------------------------
        function [f,ax] = plotRelativeError(obj,varargin)

            [f,ax] = obj.plotMSHistory('relativeError',varargin{:});

        end

        % -----------------------------------------------------------------
        % Plot the normalized imbalance of the constrained field equations.
        % Include the residual of the initial field when available.
        % -----------------------------------------------------------------
        function [f,ax] = plotRelativeResidual(obj,varargin)

            [f,ax] = obj.plotMSHistory('relativeResidual',varargin{:});

        end

        % -----------------------------------------------------------------
        % Plot the total magnetic energy in joules.
        % -----------------------------------------------------------------
        function [f,ax] = plotEnergy(obj,varargin)

            [f,ax] = obj.plotMSHistory('totalEnergy',varargin{:});

        end

        % -----------------------------------------------------------------
        % Plot the total magnetic co-energy in joules.
        % Both totalCoenergy and the original totalConergy are supported.
        % -----------------------------------------------------------------
        function [f,ax] = plotCoenergy(obj,varargin)

            [f,ax] = obj.plotMSHistory('totalCoenergy',varargin{:});

        end

        % -----------------------------------------------------------------
        % Plot the relative energy change used in the convergence test.
        % Using the recorded values preserves the first Newton update and
        % the denominator convention of solve, including zero energy.
        % -----------------------------------------------------------------
        function [f,ax] = plotEnergyResidual(obj,varargin)

            [f,ax] = obj.plotMSHistory('energyResidual',varargin{:});

        end

        % -----------------------------------------------------------------
        % Plot the actual relaxation factor applied at each Newton step.
        % -----------------------------------------------------------------
        function [f,ax] = plotRelaxationFactor(obj,varargin)

            [f,ax] = obj.plotMSHistory('relaxationFactor',varargin{:});

        end

        % -----------------------------------------------------------------
        % Plot the elapsed time per Newton iteration in milliseconds.
        % The solver stores times in seconds. Only the display is converted.
        % -----------------------------------------------------------------
        function [f,ax] = plotIterationTime(obj,varargin)

            [f,ax] = obj.plotMSHistory('iterationTime',varargin{:});

        end

        % -----------------------------------------------------------------
        % Shared plotting routine for standalone figures and GUI axes.
        % All graphics calls target the axes returned by emdlab_flib_fax.
        % -----------------------------------------------------------------
        function [f,ax] = plotMSHistory(obj,key,varargin)

            h = obj.solverHistory;
            if isempty(h) || ~isstruct(h) || ~isfield(h,'iterations') || ...
                    isempty(h.iterations) || h.iterations < 1
                error('EMDLAB:NoHistory', ...
                    'Run solve before plotting the solver history.');
            end

            % Use the number of actual updates, not the sample count.
            % A direct solve stores one sample and zero Newton updates.
            n = h.iterations;
            if isfield(h,'newtonIterations')
                n = h.newtonIterations;
            end

            initialKey = '';
            tolerance = [];
            unit = '';
            color = [0.05 0.34 0.62];
            switch key
                case 'relativeError'
                    heading = 'Relative change in magnetic vector potential';
                    label = 'Relative change in A';
                    tolerance = obj.solverSettings.relativeError;

                case 'relativeResidual'
                    heading = 'Relative equation residual';
                    label = 'Relative residual';
                    initialKey = 'initialResidual';
                    tolerance = obj.solverSettings.relativeResidual;

                case 'energyResidual'
                    heading = 'Relative change in magnetic energy';
                    label = 'Relative energy change';
                    tolerance = obj.solverSettings.relativeEnergyResidual;

                case 'totalEnergy'
                    heading = 'Total magnetic energy';
                    label = 'Energy [J]';
                    initialKey = 'initialEnergy';
                    unit = ' J';
                    color = [0.02 0.46 0.38];

                case 'totalCoenergy'
                    heading = 'Total magnetic co-energy';
                    label = 'Co-energy [J]';
                    initialKey = 'initialCoenergy';
                    unit = ' J';
                    color = [0.44 0.27 0.66];
                    if ~isfield(h,key) || isempty(h.(key))
                        key = 'totalConergy';
                    end

                case 'relaxationFactor'
                    heading = 'Newton-Raphson relaxation factor';
                    label = 'Relaxation factor';
                    color = [0.73 0.31 0.05];

                case 'iterationTime'
                    heading = 'Newton-Raphson iteration time';
                    label = 'Elapsed time [ms]';
                    unit = ' ms';

                otherwise
                    error('EMDLAB:HistoryKey','Unknown history field "%s".',key);
            end

            % Use the caller's axes if supplied. Clear only these axes and
            % reset scales when switching between logarithmic and linear data.
            [f,ax] = emdlab_flib_fax(varargin{:});
            legend(ax,'off');
            cla(ax);
            set(ax,'Visible','on','XScale','linear','YScale','linear', ...
                'XLimMode','auto','YLimMode','auto','XTickMode','auto', ...
                'YTickMode','auto','XTickLabelMode','auto','YTickLabelMode','auto');

            if n == 0 && isempty(initialKey)
                message = 'No Newton updates were required.';
                if isfield(h,'isConverged') && ~h.isConverged
                    message = 'No Newton updates were recorded.';
                end
            elseif ~isfield(h,key) || isempty(h.(key))
                message = 'This quantity was not recorded for this solve.';
            else
                message = '';
            end

            % Assign the output handles even for a plot without samples.
            if ~isempty(message)
                set(ax,'XTick',[],'YTick',[]);
                title(ax,heading);
                xlabel(ax,'');
                ylabel(ax,'');
                text(ax,0.5,0.5,message,'Units','normalized', ...
                    'HorizontalAlignment','center','Interpreter','none');
                return
            end

            % Record state quantities at steps 0 through n. For a direct
            % solve the one stored sample already represents step zero.
            y = reshape(h.(key),1,[]);
            if n == 0
                x = 0;
                y = y(end);
            else
                x = 1:numel(y);
                if ~isempty(initialKey) && isfield(h,initialKey) && ...
                        isscalar(h.(initialKey))
                    x = [0 x];
                    y = [h.(initialKey) y];
                end
            end

            if strcmp(key,'iterationTime')
                y = 1000*y;
            end

            % Preserve exact zero values. A log axis cannot display zero,
            % so use a linear scale if a convergence series contains zeros.
            useLog = ~isempty(tolerance) && all(y > 0);
            marker = 'o';
            if numel(x) > 40
                marker = 'none';
            end

            % Preserve the caller's hold setting after drawing the series.
            holdState = ax.NextPlot;
            ax.NextPlot = 'add';
            restorePlot = onCleanup(@() set(ax,'NextPlot',holdState)); 
            if useLog
                ax.YScale = 'log';
            end

            series = plot(ax,x,y,'LineWidth',1.5,'Color',color, ...
                'Marker',marker,'MarkerSize',5,'MarkerFaceColor','w');
            if numel(x) == 1
                xlim(ax,x(1)+[-0.5 0.5]);
                xticks(ax,x(1));
            else
                xlim(ax,[x(1) x(end)]);
                stride = max(1,ceil((x(end)-x(1))/10));
                xticks(ax,unique([x(1):stride:x(end) x(end)]));
            end

            % Label the current setting explicitly. The user may have
            % changed the tolerance since the field was calculated.
            last = sprintf('Final value = %.6g%s',y(end),unit);
            if ~isempty(tolerance)
                ref = plot(ax,xlim(ax),[tolerance tolerance],'--', ...
                    'Color',[0.77 0.24 0.13],'LineWidth',1.2);
                legend(ax,[series ref],{last, ...
                    sprintf('Current tolerance = %.3g',tolerance)}, ...
                    'Location','best','Interpreter','none');
            else
                legend(ax,series,{last},'Location','best','Interpreter','none');
            end
            if isfield(h,'isConverged') && ~h.isConverged
                heading = [heading ' (not converged)'];
            end
            title(ax,heading);
            xlabel(ax,'Newton iteration');
            ylabel(ax,label);
            grid(ax,'on');
            box(ax,'on');

        end

        % -----------------------------------------------------------------
        % Extend the common EMDLAB GUI with solver performance and About.
        % Preserve the parent field plots and existing MainTabGroup tag.
        % -----------------------------------------------------------------
        function gui(obj)

            f = gui@emdlab_solvers_ms2d_tlcp(obj);
            main = findobj(f,'Tag','MainTabGroup');
            if numel(main) ~= 1
                set(f,'Visible','on');
                error('EMDLAB:MainTabGroup', ...
                    'Expected one MainTabGroup in the parent solver GUI.');
            end

            tab = uitab(main,'Title','Solver Performance');
            group = uitabgroup(tab);
            summary = uitab(group,'Title','Summary');
            h = obj.solverHistory;

            if isstruct(h) && isfield(h,'iterations') && ...
                    ~isempty(h.iterations) && h.iterations > 0

                % Show the numerical status even when convergence failed.
                data = cell(0,2);
                keys = {'exitMessage','initialGuessMethod','initialScale', ...
                    'newtonIterations','solutionTime','relativeResidual', ...
                    'totalEnergy','totalCoenergy'};
                labels = {'Termination','Initial guess','Initial scale', ...
                    'Newton iterations','Solution time [s]', ...
                    'Final relative residual','Final energy [J]', ...
                    'Final co-energy [J]'};
                for i = 1:numel(keys)
                    key = keys{i};
                    if strcmp(key,'totalCoenergy') && ~isfield(h,key)
                        key = 'totalConergy';
                    end
                    if isfield(h,key) && ~isempty(h.(key))
                        value = h.(key);
                        if isnumeric(value)
                            value = sprintf('%.8g',value(end));
                        end
                        data(end+1,:) = {labels{i},char(value)}; %#ok<AGROW>
                    end
                end
                uitable('Parent',summary,'Units','normalized', ...
                    'Position',[0.04 0.05 0.92 0.90],'Data',data, ...
                    'ColumnName',{'Quantity','Value'},'RowName',[], ...
                    'ColumnWidth',{190 340},'ColumnEditable',[false false], 'FontSize', 12);

                % Direct solutions have no corrections or iteration times.
                tabs = {'Energy','totalEnergy'; ...
                    'Co-energy','totalCoenergy'; ...
                    'Residual','relativeResidual'};
                if ~isfield(h,'newtonIterations') || h.newtonIterations > 0
                    tabs = [tabs; ...
                        {'Relative error','relativeError'; ...
                        'Energy change','energyResidual'; ...
                        'Relaxation','relaxationFactor'; ...
                        'Timing','iterationTime'}];
                end
                for i = 1:size(tabs,1)
                    t = uitab(group,'Title',tabs{i,1});
                    ax = axes('Parent',t);
                    obj.plotMSHistory(tabs{i,2},ax);
                end
            else
                uicontrol('Parent',summary,'Style','text','Units','normalized', ...
                    'Position',[0.1 0.4 0.8 0.2], ...
                    'String','Run solve to view the solver history.');
            end

            % Preserve the project repository and published paper links.
            about = uitab(main,'Title','About');
            uicontrol('Parent',about,'Style','edit','Units','normalized', ...
                'Position',[0.05 0.05 0.9 0.9],'Min',0,'Max',2, ...
                'Enable','inactive','HorizontalAlignment','center', ...
                'FontSize',13,'String',{'EMDLAB', ...
                'Electrical Machines Design Laboratory','', ...
                '2-D nonlinear magneto-static solver', ...
                'First-order triangular elements','', ...
                'Repository', ...
                'https://github.com/EMDLAB-Package/emdlab-win64','', ...
                'Published paper', ...
                'https://www.sciencedirect.com/science/article/pii/S2352711025004121'});
            set(f,'Visible','on');

        end

    end

end
