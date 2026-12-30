% EMDLAB: Electrical Machines Design Laboratory
%
% Class: emdlab_g2d_face
%
% Description:
%   Represents a two-dimensional geometric face consisting of one or
%   more closed boundary loops.
%
%   The first loop defines the external boundary of the face, while
%   the remaining loops define internal boundaries (holes).
%
%   According to the EMDLAB geometry convention, all geometric loops
%   must be defined in the counterclockwise (CCW) direction.
%   During mesh boundary extraction, the connectivity of internal
%   loops is reversed to obtain clockwise (CW) hole boundaries.
%
%   This class provides functionality for:
%
%       - Storing and managing geometric boundary loops.
%       - Extracting discretized boundary vertices and edges.
%       - Extracting minimally discretized boundary representations.
%       - Generating two-dimensional triangular meshes.
%       - Constructing MATLAB polyshape objects.
%       - Defining additional mesh constraint points.
%       - Managing face identification and visualization properties.
%
%   All geometric coordinates must use a consistent length unit,
%   typically millimeters in EMDLAB geometry models.
%
% See also:
%   emdlab_g2d_db
%   emdlab_g2d_loop
%   emdlab_m2d_mm
%   emdlab_m2d_mg0

classdef emdlab_g2d_face < handle

    %% Public properties

    properties

        % Boundary loop objects defining the geometric face.
        %
        % The first element represents the external boundary.
        % Subsequent elements represent internal boundaries (holes).
        %
        % All loops must be geometrically closed and defined in the
        % counterclockwise (CCW) direction.
        %
        % Data type: Row array of emdlab_g2d_loop objects.
        loops (1,:) emdlab_g2d_loop;


        % Numerical identification of the geometric face.
        %
        % This identifier can be used by the geometry database for
        % face identification, indexing, and geometry management.
        %
        % Default value: 0.
        id (1,1) double = 0;


        % Additional mesh constraint points.
        %
        % Each row contains the Cartesian coordinates of a point
        % that is supplied to the mesh generator in addition to
        % the discretized boundary vertices.
        %
        % Format:
        %   meshPoints = [x1, y1;
        %                 x2, y2;
        %                 ...  ];
        %
        % These points do not define additional boundary edges.
        %
        % Their treatment depends on the selected mesh generator.
        meshPoints (:,2) double;


        % RGB color used for graphical representation of the face.
        %
        % Format:
        %   color = [R, G, B]
        %
        % Each color component should be between zero and one.
        %
        % Default value: Randomly generated RGB color.
        color (1,3) double = rand(1,3);


        % User-defined name of the geometric face.
        %
        % The name can be used for geometry identification,
        % visualization, and geometry database operations.
        name (1,:) char;

    end


    %% Dependent properties

    properties (Dependent = true)

        % Total number of boundary loops defining the face.
        %
        % This value is automatically calculated from the number
        % of elements stored in the loops property.
        %
        % For a face without holes:
        %   Nloops = 1
        %
        % For a face containing Nh holes:
        %   Nloops = Nh + 1
        Nloops (1,1) double;

    end


    %% Public methods

    methods

        %% Constructor

        function obj = emdlab_g2d_face()
            % EMDLAB_G2D_FACE creates an empty geometric face object.
            %
            % Syntax:
            %   obj = emdlab_g2d_face()
            %
            % Output:
            %   obj : Handle to the newly created face object.
            %
            % The boundary loops and additional mesh constraint
            % points can subsequently be assigned using the
            % corresponding public methods.

        end


        %% Add a boundary loop

        function addLoop(obj, newLoop)
            % ADDLOOP appends a boundary loop to the geometric face.
            %
            % Syntax:
            %   obj.addLoop(newLoop)
            %
            % Input:
            %   newLoop : An emdlab_g2d_loop object representing
            %             a closed geometric boundary.
            %
            % The first added loop defines the external boundary.
            % All subsequently added loops define internal
            % boundaries (holes).
            %
            % Important:
            %   All loops must be defined in the CCW direction.
            %
            %   The caller is responsible for ensuring that inner
            %   loops are located inside the external boundary
            %   and that boundary loops do not intersect.

            % Append the new loop to the existing loop array.
            obj.loops(end+1) = newLoop;

        end


        %% Get the total number of boundary loops

        function y = get.Nloops(obj)
            % GET.NLOOPS returns the total number of boundary loops.
            %
            % Syntax:
            %   N = obj.Nloops
            %
            % Output:
            %   y : Total number of stored boundary loops.
            %
            % This dependent property is evaluated whenever
            % the Nloops property is accessed.

            % Calculate the number of stored loop objects.
            y = numel(obj.loops);

        end


        %% Extract discretized boundary edges and vertices

        function [f, v] = getFacesVertices(obj)
            % GETFACESVERTICES extracts the complete discretized
            % boundary representation of the geometric face.
            %
            % Syntax:
            %   [f, v] = obj.getFacesVertices()
            %
            % Outputs:
            %   f : Boundary edge connectivity matrix (Ne-by-2).
            %       Each row contains the indices of the two
            %       vertices defining a boundary edge.
            %
            %   v : Boundary vertex coordinate matrix (Nv-by-2).
            %       Each row contains the Cartesian coordinates
            %       of a discretized boundary vertex.
            %
            % Procedure:
            %   1. Extract the mesh nodes and edge connectivity
            %      of each boundary loop.
            %
            %   2. Reverse the connectivity of internal loops
            %      to represent clockwise hole boundaries.
            %
            %   3. Convert local vertex indices into global
            %      vertex indices using cumulative offsets.
            %
            %   4. Assemble all boundary vertices and edges
            %      into unified numerical matrices.
            %
            % The resulting boundary representation can be
            % supplied directly to compatible mesh generators.


            % Get the total number of boundary loops.
            Nl = numel(obj.loops);


            % Preallocate cell arrays for storing the boundary
            % connectivity and vertices of individual loops.
            f = cell(Nl,1);
            v = cell(Nl,1);


            % Extract the discretized representation of each loop.
            for i = 1:Nl

                % Get boundary vertices and local edge connectivity.
                [v{i}, f{i}] = obj.loops(i).getMeshNodes;


                % The external boundary retains its original
                % counterclockwise (CCW) orientation.
                %
                % Reverse the direction of each internal boundary
                % edge to obtain clockwise (CW) hole boundaries.
                if i > 1

                    f{i} = fliplr(f{i});

                end

            end


            % Initialize the cumulative vertex index offset.
            Index = 0;


            % Convert local connectivity indices into global
            % connectivity indices.
            %
            % The first loop requires no index modification.
            for i = 2:Nl

                % Accumulate the number of vertices belonging
                % to all previously processed loops.
                Index = Index + size(v{i-1},1);


                % Shift the local vertex indices of the current
                % loop according to the cumulative offset.
                f{i} = f{i} + Index;

            end


            % Assemble the boundary connectivity matrix.
            f = cell2mat(f);


            % Assemble the boundary vertex coordinate matrix.
            v = cell2mat(v);


            % Optional coincident vertex merging.
            %
            % These operations can be enabled if coincident
            % boundary vertices must be merged within a specified
            % numerical tolerance.
            %
            % The connectivity matrix must subsequently be
            % updated according to the new vertex numbering.
            %
            % [v, ~, ic] = uniquetol(v, 1e-6, 'ByRows', true);
            % f = ic(f);

        end


        %% Extract minimally discretized boundary edges and vertices

        function [f, v] = getFacesVerticesMinimal(obj)
            % GETFACESVERTICESMINIMAL extracts a simplified boundary
            % representation of the geometric face.
            %
            % Syntax:
            %   [f, v] = obj.getFacesVerticesMinimal()
            %
            % Outputs:
            %   f : Simplified boundary edge connectivity matrix.
            %
            %   v : Simplified boundary vertex coordinate matrix.
            %
            % Unlike getFacesVertices, this method uses the
            % getMeshNodesMinimal method of each boundary loop.
            %
            % The simplified representation is used by advanced
            % EMDLAB mesh generators as an auxiliary description
            % of the geometric domain.
            %
            % The orientation and global numbering conventions
            % are identical to those of getFacesVertices.


            % Get the total number of boundary loops.
            Nl = numel(obj.loops);


            % Preallocate cell arrays for storing the simplified
            % connectivity and vertices of individual loops.
            f = cell(Nl,1);
            v = cell(Nl,1);


            % Extract the simplified representation of each loop.
            for i = 1:Nl

                % Get minimally discretized boundary vertices
                % and their corresponding local connectivity.
                [v{i}, f{i}] = obj.loops(i).getMeshNodesMinimal;


                % Reverse the connectivity of internal loops
                % to represent clockwise hole boundaries.
                if i > 1

                    f{i} = fliplr(f{i});

                end

            end


            % Initialize the cumulative vertex index offset.
            Index = 0;


            % Convert local connectivity indices into global
            % connectivity indices.
            for i = 2:Nl

                % Update the cumulative number of vertices.
                Index = Index + size(v{i-1},1);


                % Shift the connectivity indices of the
                % current boundary loop.
                f{i} = f{i} + Index;

            end


            % Assemble the simplified connectivity matrix.
            f = cell2mat(f);


            % Assemble the simplified vertex coordinate matrix.
            v = cell2mat(v);

        end


        %% Generate a two-dimensional triangular mesh

        function m = getMesh(obj, meshGenerator)
            % GETMESH generates a two-dimensional triangular mesh
            % for the geometric face using the selected EMDLAB
            % mesh generation algorithm.
            %
            % Syntax:
            %   m = obj.getMesh(meshGenerator)
            %
            % Input:
            %   meshGenerator : Name of the mesh generation
            %                   algorithm.
            %
            % Supported mesh generators:
            %
            %   'mm'   : Basic triangular mesh generator.
            %
            %   'mg0'  : Advanced triangular mesh generator 0.
            %   'mg1'  : Advanced triangular mesh generator 1.
            %   'mg2'  : Advanced triangular mesh generator 2.
            %   'mg3'  : Advanced triangular mesh generator 3.
            %   'mg4'  : Advanced triangular mesh generator 4.
            %   'mg5'  : Advanced triangular mesh generator 5.
            %   'mg6'  : Advanced triangular mesh generator 6.
            %   'mg7'  : Advanced triangular mesh generator 7.
            %   'mg8'  : Advanced triangular mesh generator 8.
            %   'mg9'  : Advanced triangular mesh generator 9.
            %   'mg10' : Advanced triangular mesh generator 10.
            %
            % Output:
            %   m : Generated mesh returned by the selected
            %       mesh generation algorithm.
            %
            % The complete discretized boundary representation
            % and additional mesh constraint points are supplied
            % to the selected mesh generator.
            %
            % Advanced mesh generators additionally receive the
            % minimally discretized boundary representation.


            % Extract the complete boundary connectivity
            % and boundary vertex coordinates.
            [f, v] = obj.getFacesVertices;


            % Append additional mesh constraint points to the
            % boundary vertex coordinate matrix.
            %
            % Existing boundary connectivity remains unchanged
            % because the additional points are appended after
            % all boundary vertices.
            v = [v; obj.meshPoints];


            % Select the requested mesh generation algorithm.
            switch meshGenerator

                case 'mm'

                    % Basic triangular mesh generation using
                    % the complete boundary representation
                    % and additional mesh constraint points.
                    m = emdlab_m2d_mm(f, v);


                case {'mg0', 'mg1', 'mg2', 'mg3', 'mg4', ...
                      'mg5', 'mg6', 'mg7', 'mg8', 'mg9', 'mg10'}

                    % Extract the minimally discretized
                    % boundary representation.
                    [f1, v1] = obj.getFacesVerticesMinimal;


                    % Construct the complete MATLAB function
                    % name corresponding to the selected
                    % mesh generation algorithm.
                    %
                    % Example:
                    %   meshGenerator = 'mg0'
                    %   functionName  = 'emdlab_m2d_mg0'
                    functionName = ['emdlab_m2d_', ...
                                    char(meshGenerator)];


                    % Check whether the requested mesh generator
                    % is available on the MATLAB search path.
                    if isempty(which(functionName))

                        error('Mesh generator "%s" is not available.', ...
                              meshGenerator);

                    end


                    % Create a function handle for the selected
                    % mesh generation algorithm.
                    meshFunction = str2func(functionName);


                    % Generate the triangular mesh using:
                    %
                    %   f  : Complete boundary connectivity.
                    %   v  : Complete boundary vertices and
                    %        additional mesh constraint points.
                    %   f1 : Simplified boundary connectivity.
                    %   v1 : Simplified boundary vertices.
                    m = meshFunction(f, v, f1, v1);


                otherwise

                    % Report an error when the requested mesh
                    % generation algorithm is not supported.
                    error('Unknown mesh generator "%s".', ...
                          meshGenerator);

            end

        end


        %% Generate a mesh using a polyshape representation

        function m = getMeshNew(obj)
            % GETMESHNEW generates a two-dimensional triangular
            % mesh using a MATLAB polyshape representation
            % of the geometric face.
            %
            % Syntax:
            %   m = obj.getMeshNew()
            %
            % Output:
            %   m : Generated two-dimensional triangular mesh.
            %
            % This method supplies the complete discretized
            % boundary representation and a MATLAB polyshape
            % object to the emdlab_m2d_mg0 mesh generator.
            %
            % Note:
            %   This method requires a compatible three-input
            %   implementation of emdlab_m2d_mg0.
            %
            %   Additional mesh constraint points stored in
            %   meshPoints are not included by this method.


            % Extract the complete discretized boundary
            % connectivity and vertex coordinates.
            [f, v] = obj.getFacesVertices;


            % Generate the mesh using the boundary representation
            % and the corresponding MATLAB polyshape object.
            m = emdlab_m2d_mg0(f, v, obj.getPolyshape);

        end


        %% Construct a MATLAB polyshape object

        function p = getPolyshape(obj)
            % GETPOLYSHAPE constructs a MATLAB polyshape object
            % representing the geometric face.
            %
            % Syntax:
            %   p = obj.getPolyshape()
            %
            % Output:
            %   p : MATLAB polyshape object representing the
            %       external boundary and internal holes.
            %
            % The first boundary loop is used to initialize
            % the polygonal domain.
            %
            % The remaining loops are added as internal
            % boundaries using the addboundary method.
            %
            % The geometric accuracy of the resulting polyshape
            % depends on the discretization of the boundary loops.
            %
            % Requirements:
            %   The face must contain at least one boundary loop.
            %   Internal loops must be properly located inside
            %   the external boundary.


            % Construct the polygonal domain using the first
            % loop, which represents the external boundary.
            p = polyshape(obj.loops(1).getMeshNodes);


            % Add the remaining boundary loops to the
            % polygonal domain.
            for i = 2:numel(obj.loops)

                % Add the current internal boundary.
                p = p.addboundary(obj.loops(i).getMeshNodes);

            end

        end


        %% Add additional mesh constraint points

        function addMeshPoints(obj, p)
            % ADDMESHPOINTS appends additional mesh constraint
            % points to the geometric face.
            %
            % Syntax:
            %   obj.addMeshPoints(p)
            %
            % Input:
            %   p : N-by-2 matrix containing the Cartesian
            %       coordinates of additional mesh points.
            %
            % Example:
            %   p = [10, 20;
            %        15, 25;
            %        20, 30];
            %
            %   obj.addMeshPoints(p);
            %
            % Additional mesh points can be used to introduce
            % prescribed vertex locations into the input of
            % compatible mesh generation algorithms.
            %
            % Existing mesh constraint points are preserved.
            %
            % The caller is responsible for ensuring that the
            % supplied points are located within the appropriate
            % geometric domain.


            % Append the new points to the existing matrix
            % of additional mesh constraint points.
            obj.meshPoints = [obj.meshPoints; p];

        end

    end

end