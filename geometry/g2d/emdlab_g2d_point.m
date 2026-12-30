% EMDLAB: Electrical Machines Design Laboratory
%
% Class: emdlab_g2d_point
%
% Description:
%   Represents a two-dimensional geometric point in the Cartesian
%   coordinate system.
%
%   This class is one of the fundamental geometric entities used
%   in the EMDLAB two-dimensional geometry module. Point objects
%   can be used for constructing lines, circular arcs, splines,
%   closed loops, and other geometric entities.
%
%   A point can also be interpreted as a two-dimensional vector
%   originating from the origin of the Cartesian coordinate system.
%
%   This class provides functionality for:
%
%       - Defining and modifying Cartesian coordinates.
%       - Managing point identification and edge dependencies.
%       - Defining local mesh size constraints.
%       - Performing vector arithmetic operations.
%       - Calculating vector lengths and unit vectors.
%       - Calculating distances from points and lines.
%       - Calculating inner and cross products.
%       - Performing geometric rotations and translations.
%       - Performing radial displacements.
%       - Calculating the polar angle of a point.
%       - Creating independent copies of point objects.
%
%   This class inherits from:
%
%       handle:
%           Provides reference-based object behavior.
%
%       matlab.mixin.Copyable:
%           Provides functionality for creating independent copies
%           of point objects using the copy method.
%
%       emdlab_g2d_constants:
%           Provides common constants used by the EMDLAB
%           two-dimensional geometry module.
%
%   All geometric coordinates, distances, and mesh sizes must
%   use a consistent length unit, typically millimeters in EMDLAB.
%
% See also:
%   emdlab_g2d_db
%   emdlab_g2d_line
%   emdlab_g2d_loop
%   emdlab_g2d_face
%   emdlab_g2d_constants

classdef emdlab_g2d_point < handle & matlab.mixin.Copyable & emdlab_g2d_constants

    %% Public properties

    properties

        % Cartesian x-coordinate of the point.
        %
        % Default value: 0.
        x (1,1) double = 0;


        % Cartesian y-coordinate of the point.
        %
        % Default value: 0.
        y (1,1) double = 0;


        % Numerical identification of the geometric point.
        %
        % This identifier can be used by the geometry database
        % for point indexing, identification, and management.
        %
        % Default value: 0.
        id (1,1) double = 0;


        % Identifiers of geometric edges associated with this point.
        %
        % This property stores the IDs of edges that use the
        % current point in their construction.
        %
        % The information can be used by the geometry database
        % to manage dependencies between points and edges.
        ids (1,:) double;


        % Identifiers associated with auxiliary point usage.
        %
        % Auxiliary points may include:
        %
        %   - Center points of circular arcs.
        %   - Intermediate control points of splines.
        %   - Other points used for geometric construction.
        %
        % These points are not necessarily endpoints of
        % geometric edges.
        uids (1,:) double;


        % Local characteristic mesh size associated with the point.
        %
        % This parameter specifies the desired local mesh size
        % in the vicinity of the geometric point.
        %
        % It is particularly useful when exporting geometries
        % to external mesh generators such as Gmsh.
        %
        % The value should be positive and expressed in the
        % same length unit as the geometric coordinates.
        %
        % Default value: 1.
        meshSize (1,1) double = 1;

    end


    %% Public methods

    methods

        %% Constructor

        function obj = emdlab_g2d_point(varargin)
            % EMDLAB_G2D_POINT creates a two-dimensional point object.
            %
            % Syntax:
            %   obj = emdlab_g2d_point()
            %   obj = emdlab_g2d_point(x, y)
            %   obj = emdlab_g2d_point([x, y])
            %
            % Inputs:
            %   x   : Cartesian x-coordinate.
            %   y   : Cartesian y-coordinate.
            %
            %   Alternatively, the coordinates can be supplied
            %   as a two-element numerical vector.
            %
            % Output:
            %   obj : Newly created emdlab_g2d_point object.
            %
            % When no input arguments are supplied, the point
            % is initialized at the origin (0,0).


            % Initialize the point using a coordinate vector.
            if nargin == 1

                obj.x = varargin{1}(1);
                obj.y = varargin{1}(2);


            % Initialize the point using individual coordinates.
            elseif nargin == 2

                obj.x = varargin{1};
                obj.y = varargin{2};

            end

        end


        %% Coordinate assignment and retrieval methods

        function setX(obj, newX)
            % SETX assigns a new Cartesian x-coordinate.
            %
            % Syntax:
            %   obj.setX(newX)
            %
            % Input:
            %   newX : New x-coordinate of the point.
            %
            % The y-coordinate remains unchanged.
            % The original point object is modified.

            obj.x = newX;

        end


        function setY(obj, newY)
            % SETY assigns a new Cartesian y-coordinate.
            %
            % Syntax:
            %   obj.setY(newY)
            %
            % Input:
            %   newY : New y-coordinate of the point.
            %
            % The x-coordinate remains unchanged.
            % The original point object is modified.

            obj.y = newY;

        end


        function setCoordinates(obj, newX, newY)
            % SETCOORDINATES assigns new Cartesian coordinates.
            %
            % Syntax:
            %   obj.setCoordinates(newX, newY)
            %
            % Inputs:
            %   newX : New Cartesian x-coordinate.
            %   newY : New Cartesian y-coordinate.
            %
            % Both coordinates of the original point object
            % are modified.

            obj.x = newX;
            obj.y = newY;

        end


        function val = getX(obj)
            % GETX returns the Cartesian x-coordinate.
            %
            % Syntax:
            %   val = obj.getX()
            %
            % Output:
            %   val : Cartesian x-coordinate of the point.

            val = obj.x;

        end


        function val = getY(obj)
            % GETY returns the Cartesian y-coordinate.
            %
            % Syntax:
            %   val = obj.getY()
            %
            % Output:
            %   val : Cartesian y-coordinate of the point.

            val = obj.y;

        end


        function vec = getVector(obj)
            % GETVECTOR returns the Cartesian coordinate vector.
            %
            % Syntax:
            %   vec = obj.getVector()
            %
            % Output:
            %   vec : 1-by-2 numerical row vector.
            %
            %         vec = [x, y]
            %
            % This method is useful when numerical coordinates
            % are required instead of a geometric point object.

            vec = [obj.x, obj.y];

        end


        function setVector(obj, vec)
            % SETVECTOR assigns coordinates from a numerical vector.
            %
            % Syntax:
            %   obj.setVector(vec)
            %
            % Input:
            %   vec : Numerical vector containing the Cartesian
            %         coordinates in the form [x, y].
            %
            % The original point object is modified.

            obj.x = vec(1);
            obj.y = vec(2);

        end


        %% Vector normalization methods

        function u = getUnitVector(obj)
            % GETUNITVECTOR returns the corresponding unit vector.
            %
            % Syntax:
            %   u = obj.getUnitVector()
            %
            % Output:
            %   u : 1-by-2 numerical unit vector directed from
            %       the origin toward the current point.
            %
            % Mathematical formulation:
            %
            %   r = sqrt(x^2 + y^2)
            %   u = [x, y] / r
            %
            % The original point object remains unchanged.
            %
            % Note:
            %   The point must not be located at the origin,
            %   since the direction of a zero-length vector
            %   is undefined.

            u = obj.getVector / obj.getRadialLength;

        end


        function normalize(obj)
            % NORMALIZE converts the point into a unit vector.
            %
            % Syntax:
            %   obj.normalize()
            %
            % Mathematical formulation:
            %
            %   r = sqrt(x^2 + y^2)
            %
            %   x_new = x / r
            %   y_new = y / r
            %
            % The original direction is preserved, while the
            % radial distance from the origin becomes unity.
            %
            % Unlike getUnitVector, this method directly modifies
            % the original point object.
            %
            % Note:
            %   Normalization of a zero-length vector is undefined.


            % Calculate the current vector magnitude.
            dfo = obj.getDistanceFromOrigin;


            % Divide each coordinate by the vector magnitude.
            obj.x = obj.x / dfo;
            obj.y = obj.y / dfo;

        end


        %% Arithmetic operator overloading

        function p2 = plus(obj, p1)
            % PLUS overloads the addition operator (+).
            %
            % Syntax:
            %   p2 = obj + p1
            %
            % Input:
            %   p1 : Second emdlab_g2d_point object.
            %
            % Output:
            %   p2 : Newly created point representing the
            %        component-wise sum of the two points.
            %
            % Mathematical formulation:
            %
            %   x2 = x + x1
            %   y2 = y + y1
            %
            % Neither of the original point objects is modified.
            %
            % The resulting point has default identification,
            % dependency, and mesh size properties.

            p2 = emdlab_g2d_point(obj.x + p1.x, ...
                                 obj.y + p1.y);

        end


        function p2 = minus(obj, p1)
            % MINUS overloads the subtraction operator (-).
            %
            % Syntax:
            %   p2 = obj - p1
            %
            % Input:
            %   p1 : Point to be subtracted from the current point.
            %
            % Output:
            %   p2 : Newly created point representing the
            %        component-wise difference.
            %
            % Mathematical formulation:
            %
            %   x2 = x - x1
            %   y2 = y - y1
            %
            % The resulting point can be interpreted as a
            % displacement vector directed from p1 toward obj.
            %
            % Neither of the original point objects is modified.

            p2 = emdlab_g2d_point(obj.x - p1.x, ...
                                 obj.y - p1.y);

        end


        function p2 = mtimes(lInput, rInput)
            % MTIMES overloads the multiplication operator (*).
            %
            % Syntax:
            %   p2 = p0 * p1
            %   p2 = p0 * a
            %   p2 = a * p0
            %
            % Inputs:
            %   lInput : Left-hand operand.
            %   rInput : Right-hand operand.
            %
            % Supported combinations:
            %
            %   1. Point multiplied by another point.
            %   2. Point multiplied by a numerical scalar.
            %   3. Numerical scalar multiplied by a point.
            %
            % Output:
            %   p2 : Newly created emdlab_g2d_point object.
            %
            % For scalar multiplication:
            %
            %   x2 = a*x
            %   y2 = a*y
            %
            % For point-point multiplication, the original
            % EMDLAB implementation uses:
            %
            %   x2 = xL*xR - yL*yR
            %   y2 = xL*yR - yL*xR
            %
            % This operation is not equivalent to conventional
            % complex-number multiplication.
            %
            % For inner and cross products, use the dot and
            % cross methods, respectively.
            %
            % Neither of the original operands is modified.


            % Case 1: Multiplication of two point objects.
            if isa(lInput, 'emdlab_g2d_point') && ...
               isa(rInput, 'emdlab_g2d_point')

                % Create a new point object.
                p2 = emdlab_g2d_point(0,0);

                % Calculate the resulting Cartesian components.
                p2.x = lInput.x * rInput.x - ...
                       lInput.y * rInput.y;

                p2.y = lInput.x * rInput.y - ...
                       lInput.y * rInput.x;


            % Case 2: Multiplication of a point by a scalar.
            elseif isa(lInput, 'emdlab_g2d_point') && ...
                   isscalar(rInput)

                p2 = emdlab_g2d_point(rInput*lInput.x, ...
                                     rInput*lInput.y);


            % Case 3: Multiplication of a scalar by a point.
            elseif isa(rInput, 'emdlab_g2d_point') && ...
                   isscalar(lInput)

                p2 = emdlab_g2d_point(lInput*rInput.x, ...
                                     lInput*rInput.y);


            % Unsupported operand combination.
            else

                error('Unsupported multiplication type.');

            end

        end


        %% Distance and magnitude calculation methods

        function d = getRadialLength(obj)
            % GETRADIALLENGTH returns the radial distance of the
            % point from the origin.
            %
            % Syntax:
            %   d = obj.getRadialLength()
            %
            % Output:
            %   d : Nonnegative radial distance.
            %
            % Mathematical formulation:
            %
            %   d = sqrt(x^2 + y^2)
            %
            % This value is also the Euclidean magnitude of
            % the corresponding two-dimensional vector.

            d = sqrt(obj.x.^2 + obj.y.^2);

        end


        function d = norm(obj)
            % NORM overloads the MATLAB norm function for a point.
            %
            % Syntax:
            %   d = norm(obj)
            %   d = obj.norm()
            %
            % Output:
            %   d : Euclidean magnitude of the point vector.
            %
            % This method is equivalent to getRadialLength.

            d = obj.getRadialLength;

        end


        function d = getDistanceFromOrigin(obj)
            % GETDISTANCEFROMORIGIN calculates the Euclidean
            % distance between the point and the origin.
            %
            % Syntax:
            %   d = obj.getDistanceFromOrigin()
            %
            % Output:
            %   d : Distance from the origin (0,0).
            %
            % Mathematical formulation:
            %
            %   d = sqrt(x^2 + y^2)
            %
            % This method is equivalent to getRadialLength.

            d = sqrt(obj.x.^2 + obj.y.^2);

        end


        function d = getDistanceFromPoint(obj, p)
            % GETDISTANCEFROMPOINT calculates the Euclidean
            % distance between two geometric points.
            %
            % Syntax:
            %   d = obj.getDistanceFromPoint(p)
            %
            % Input:
            %   p : Reference emdlab_g2d_point object.
            %
            % Output:
            %   d : Nonnegative distance between the two points.
            %
            % Mathematical formulation:
            %
            %   d = sqrt((x-xp)^2 + (y-yp)^2)
            %
            % Neither of the point objects is modified.

            d = sqrt((obj.x - p.x).^2 + ...
                     (obj.y - p.y).^2);

        end


        function d = getDistanceFromLine(obj, l)
            % GETDISTANCEFROMLINE calculates the shortest distance
            % between a geometric point and a straight line.
            %
            % Syntax:
            %   d = obj.getDistanceFromLine(l)
            %
            % Input:
            %   l : emdlab_g2d_line object.
            %
            % Output:
            %   d : Perpendicular distance from the point to
            %       the infinite straight line.
            %
            % The line is represented by:
            %
            %   l.p0 : Reference point on the line.
            %   l.u  : Unit direction vector of the line.
            %
            % Mathematical formulation:
            %
            %   v = P - P0
            %   vp = dot(v,u)*u
            %   vn = v - vp
            %   d = norm(vn)
            %
            % The calculation assumes that l.u is a unit vector.
            %
            % Note:
            %   The distance is calculated with respect to the
            %   infinite line, not a finite line segment.


            % Validate input argument types.
            arguments
                obj (1,1) emdlab_g2d_point;
                l   (1,1) emdlab_g2d_line;
            end


            % Construct the displacement vector from the
            % reference point of the line to the current point.
            p0p = obj - l.p0;


            % Remove the component parallel to the line.
            % The remaining vector is perpendicular to the line.
            n = p0p - p0p.dot(l.u) * l.u;


            % Calculate the magnitude of the perpendicular vector.
            d = n.getDistanceFromOrigin;

        end


        %% Distance modification methods

        function setDistanceFromPoint(obj, p, d)
            % SETDISTANCEFROMPOINT modifies the position of the
            % current point to achieve a prescribed distance
            % from a reference point.
            %
            % Syntax:
            %   obj.setDistanceFromPoint(p, d)
            %
            % Inputs:
            %   p : Reference emdlab_g2d_point object.
            %   d : Desired distance from the reference point.
            %
            % Mathematical formulation:
            %
            %   u = (P - Pref) / norm(P - Pref)
            %
            %   Pnew = Pref + d*u
            %
            % For nonnegative d, the original direction from
            % the reference point toward the current point
            % is preserved.
            %
            % A negative value of d places the point on the
            % opposite side of the reference point.
            %
            % The original point object is modified.
            %
            % Note:
            %   The current and reference points must not
            %   initially coincide.


            % Construct the displacement vector from the
            % reference point to the current point.
            u12 = obj - p;


            % Convert the displacement vector into a unit vector.
            u12.normalize;


            % Calculate the new Cartesian coordinates.
            obj.x = p.x + d*u12.x;
            obj.y = p.y + d*u12.y;

        end


        function setDistanceFromLine(obj, l, d)
            % SETDISTANCEFROMLINE modifies the position of the
            % current point to achieve a prescribed perpendicular
            % distance from a straight line.
            %
            % Syntax:
            %   obj.setDistanceFromLine(l, d)
            %
            % Inputs:
            %   l : Reference emdlab_g2d_line object.
            %   d : Desired perpendicular distance.
            %
            % The displacement vector from the reference point
            % of the line is decomposed into parallel and
            % perpendicular components.
            %
            % Mathematical formulation:
            %
            %   v  = P - P0
            %   vp = dot(v,u)*u
            %   vn = v - vp
            %   un = vn / norm(vn)
            %
            %   Pnew = P0 + vp + d*un
            %
            % The orthogonal projection of the point onto
            % the line remains unchanged.
            %
            % For nonnegative d, the point remains on its
            % original side of the line.
            %
            % A negative value of d moves the point to the
            % opposite side of the line.
            %
            % The original point object is modified.
            %
            % Notes:
            %   The line direction vector must be normalized.
            %
            %   The point must not initially lie on the line,
            %   since its perpendicular direction would be
            %   undefined.


            % Construct the displacement vector.
            u12 = obj - l.p0;


            % Calculate the component parallel to the line.
            vp = l.u.dot(u12) * l.u;


            % Calculate the component perpendicular to the line.
            vn = u12 - vp;


            % Normalize the perpendicular component.
            vn.normalize;


            % Construct the point at the prescribed distance.
            newPoint = l.p0 + vp + d*vn;


            % Update the coordinates of the original point.
            obj.setCoordinates(newPoint.x, newPoint.y);

        end


        %% Inner and cross product methods

        function val = outerProduct(obj, p)
            % OUTERPRODUCT calculates the scalar two-dimensional
            % cross product of two point vectors.
            %
            % Syntax:
            %   val = obj.outerProduct(p)
            %
            % Input:
            %   p : Second emdlab_g2d_point object.
            %
            % Output:
            %   val : Scalar z-component of the cross product.
            %
            % Mathematical formulation:
            %
            %   val = x*yp - y*xp
            %
            % Geometric interpretation:
            %
            %   val > 0 : Counterclockwise relative orientation.
            %   val < 0 : Clockwise relative orientation.
            %   val = 0 : Linearly dependent vectors.
            %
            % The absolute value represents the area of the
            % parallelogram spanned by the two vectors.
            %
            % Note:
            %   Despite its name, this method returns a scalar
            %   cross product rather than a conventional
            %   matrix-valued outer product.

            val = obj.x * p.y - obj.y * p.x;

        end


        function val = cross(obj, p1)
            % CROSS calculates the scalar two-dimensional
            % cross product of two point vectors.
            %
            % Syntax:
            %   val = cross(obj, p1)
            %   val = obj.cross(p1)
            %
            % Input:
            %   p1 : Second emdlab_g2d_point object.
            %
            % Output:
            %   val : Scalar z-component of the cross product.
            %
            % Mathematical formulation:
            %
            %   val = x*y1 - y*x1
            %
            % This method is equivalent to outerProduct.
            %
            % It is useful for determining relative vector
            % orientation, geometric intersections, and
            % clockwise or counterclockwise arrangements.

            val = obj.x * p1.y - obj.y * p1.x;

        end


        function val = innerProduct(obj, p)
            % INNERPRODUCT calculates the Euclidean inner product
            % of two point vectors.
            %
            % Syntax:
            %   val = obj.innerProduct(p)
            %
            % Input:
            %   p : Second emdlab_g2d_point object.
            %
            % Output:
            %   val : Scalar inner product.
            %
            % Mathematical formulation:
            %
            %   val = x*xp + y*yp
            %
            % Equivalently:
            %
            %   val = norm(obj)*norm(p)*cos(theta)
            %
            % where theta is the angle between the two vectors.

            val = obj.x * p.x + obj.y * p.y;

        end


        function val = dot(obj, p1)
            % DOT calculates the scalar dot product of two
            % point vectors.
            %
            % Syntax:
            %   val = dot(obj, p1)
            %   val = obj.dot(p1)
            %
            % Input:
            %   p1 : Second emdlab_g2d_point object.
            %
            % Output:
            %   val : Scalar dot product.
            %
            % Mathematical formulation:
            %
            %   val = x*x1 + y*y1
            %
            % This method is equivalent to innerProduct.
            %
            % It is particularly useful for calculating vector
            % projections and determining orthogonality.

            val = obj.x * p1.x + obj.y * p1.y;

        end


        %% Geometric rotation methods

        function rotateAroundOrigin(obj, angle)
            % ROTATEAROUNDORIGIN rotates the current point
            % around the origin of the Cartesian coordinate system.
            %
            % Syntax:
            %   obj.rotateAroundOrigin(angle)
            %
            % Input:
            %   angle : Rotation angle supplied to ext_protate2.
            %
            % For a conventional counterclockwise rotation
            % through an angle theta:
            %
            %   x_new = x*cos(theta) - y*sin(theta)
            %   y_new = x*sin(theta) + y*cos(theta)
            %
            % The radial distance from the origin is preserved.
            %
            % The original point object is modified.
            %
            % The angle unit and sign convention must conform
            % to the implementation of ext_protate2.


            % Rotate the coordinate vector and update the point.
            obj.setVector(ext_protate2(obj.getVector, angle));

        end


        function rotateAroundPoint(obj, p0, angle)
            % ROTATEAROUNDPOINT rotates the current point
            % around an arbitrary reference point.
            %
            % Syntax:
            %   obj.rotateAroundPoint(p0, angle)
            %
            % Inputs:
            %   p0    : Reference point defining the rotation center.
            %   angle : Rotation angle supplied to ext_protate2.
            %
            % The distance between the current point and the
            % rotation center remains unchanged.
            %
            % The original point object is modified.
            % The reference point remains unchanged.
            %
            % The angle unit and sign convention must conform
            % to the implementation of ext_protate2.


            % Rotate the coordinate vector around the specified
            % reference point and update the original object.
            obj.setVector(ext_protate2(obj.getVector, ...
                                     angle, p0.getVector));

        end


        function p = getRotateAroundOrigin(obj, angle)
            % GETROTATEAROUNDORIGIN creates a new point obtained
            % by rotating the current point around the origin.
            %
            % Syntax:
            %   p = obj.getRotateAroundOrigin(angle)
            %
            % Input:
            %   angle : Rotation angle supplied to ext_protate2.
            %
            % Output:
            %   p : Newly created rotated point object.
            %
            % The original point object remains unchanged.
            %
            % The new point contains the rotated coordinates
            % and default values for all other properties.


            % Create a new point at the origin.
            p = emdlab_g2d_point(0,0);


            % Assign the rotated Cartesian coordinates.
            p.setVector(ext_protate2(obj.getVector, angle));

        end


        function p = getRotateAroundPoint(obj, p0, angle)
            % GETROTATEAROUNDPOINT creates a new point obtained
            % by rotating the current point around an arbitrary
            % reference point.
            %
            % Syntax:
            %   p = obj.getRotateAroundPoint(p0, angle)
            %
            % Inputs:
            %   p0    : Reference point defining the rotation center.
            %   angle : Rotation angle supplied to ext_protate2.
            %
            % Output:
            %   p : Newly created rotated point object.
            %
            % Both the original point and the reference point
            % remain unchanged.
            %
            % The new point contains the rotated coordinates
            % and default values for all other properties.


            % Create a new point at the origin.
            p = emdlab_g2d_point(0,0);


            % Assign the coordinates obtained by rotating the
            % original point around the reference point.
            p.setVector(ext_protate2(obj.getVector, ...
                                   angle, p0.getVector));

        end


        %% Geometric translation methods

        function shift(obj, xsh, ysh)
            % SHIFT translates the current point in both
            % Cartesian coordinate directions.
            %
            % Syntax:
            %   obj.shift(xsh, ysh)
            %
            % Inputs:
            %   xsh : Displacement along the x-axis.
            %   ysh : Displacement along the y-axis.
            %
            % Mathematical formulation:
            %
            %   x_new = x + xsh
            %   y_new = y + ysh
            %
            % Positive and negative displacements are supported.
            %
            % The original point object is modified.

            obj.x = obj.x + xsh;
            obj.y = obj.y + ysh;

        end


        function shiftX(obj, xsh)
            % SHIFTX translates the current point along the x-axis.
            %
            % Syntax:
            %   obj.shiftX(xsh)
            %
            % Input:
            %   xsh : Displacement along the x-axis.
            %
            % A positive displacement moves the point toward
            % the positive x-direction.
            %
            % The y-coordinate remains unchanged.
            % The original point object is modified.

            obj.x = obj.x + xsh;

        end


        function shiftY(obj, ysh)
            % SHIFTY translates the current point along the y-axis.
            %
            % Syntax:
            %   obj.shiftY(ysh)
            %
            % Input:
            %   ysh : Displacement along the y-axis.
            %
            % A positive displacement moves the point toward
            % the positive y-direction.
            %
            % The x-coordinate remains unchanged.
            % The original point object is modified.

            obj.y = obj.y + ysh;

        end


        function p = getShift(obj, varargin)
            % GETSHIFT creates a translated copy of the point.
            %
            % Syntax:
            %   p = obj.getShift(xsh, ysh)
            %
            % Inputs:
            %   xsh : Displacement along the x-axis.
            %   ysh : Displacement along the y-axis.
            %
            % Output:
            %   p : Independent translated copy of the point.
            %
            % Unlike shift, this method does not modify the
            % original point object.
            %
            % All existing properties are copied, including
            % identification, dependency, and mesh size data.


            % Create an independent copy of the original point.
            p = copy(obj);


            % Translate the copied point.
            p.shift(varargin{:});

        end


        function p = getShiftX(obj, varargin)
            % GETSHIFTX creates a copy of the point translated
            % along the x-axis.
            %
            % Syntax:
            %   p = obj.getShiftX(xsh)
            %
            % Input:
            %   xsh : Displacement along the x-axis.
            %
            % Output:
            %   p : Independent translated copy of the point.
            %
            % The original point remains unchanged.
            % All existing properties are copied.


            % Create an independent copy of the original point.
            p = copy(obj);


            % Translate the copied point along the x-axis.
            p.shiftX(varargin{:});

        end


        function p = getShiftY(obj, varargin)
            % GETSHIFTY creates a copy of the point translated
            % along the y-axis.
            %
            % Syntax:
            %   p = obj.getShiftY(ysh)
            %
            % Input:
            %   ysh : Displacement along the y-axis.
            %
            % Output:
            %   p : Independent translated copy of the point.
            %
            % The original point remains unchanged.
            % All existing properties are copied.


            % Create an independent copy of the original point.
            p = copy(obj);


            % Translate the copied point along the y-axis.
            p.shiftY(varargin{:});

        end


        %% Cartesian and radial displacement methods

        function moveX(obj, deltaX)
            % MOVEX displaces the current point along the x-axis.
            %
            % Syntax:
            %   obj.moveX(deltaX)
            %
            % Input:
            %   deltaX : Cartesian displacement along the x-axis.
            %
            % Mathematical formulation:
            %
            %   x_new = x + deltaX
            %
            % This method is equivalent to shiftX.
            %
            % The original point object is modified.

            obj.x = obj.x + deltaX;

        end


        function moveY(obj, deltaY)
            % MOVEY displaces the current point along the y-axis.
            %
            % Syntax:
            %   obj.moveY(deltaY)
            %
            % Input:
            %   deltaY : Cartesian displacement along the y-axis.
            %
            % Mathematical formulation:
            %
            %   y_new = y + deltaY
            %
            % This method is equivalent to shiftY.
            %
            % The original point object is modified.

            obj.y = obj.y + deltaY;

        end


        function moveXY(obj, deltaX, deltaY)
            % MOVEXY displaces the current point in both
            % Cartesian coordinate directions.
            %
            % Syntax:
            %   obj.moveXY(deltaX, deltaY)
            %
            % Inputs:
            %   deltaX : Displacement along the x-axis.
            %   deltaY : Displacement along the y-axis.
            %
            % Mathematical formulation:
            %
            %   x_new = x + deltaX
            %   y_new = y + deltaY
            %
            % This method is equivalent to shift.
            %
            % The original point object is modified.

            obj.x = obj.x + deltaX;
            obj.y = obj.y + deltaY;

        end


        function moveRadial(obj, deltaR)
            % MOVERADIAL displaces the current point along
            % its radial direction with respect to the origin.
            %
            % Syntax:
            %   obj.moveRadial(deltaR)
            %
            % Input:
            %   deltaR : Prescribed radial displacement.
            %
            % Mathematical formulation:
            %
            %   r = sqrt(x^2 + y^2)
            %
            %   ux = x/r
            %   uy = y/r
            %
            %   x_new = x + deltaR*ux
            %   y_new = y + deltaR*uy
            %
            % A positive displacement moves the point outward.
            % A negative displacement moves the point inward.
            %
            % The polar angle remains unchanged provided that
            % the point does not reach or cross the origin.
            %
            % If deltaR < -r, the point crosses the origin
            % and its polar angle changes by pi radians.
            %
            % This method is particularly useful for constructing
            % and modifying circular electrical machine geometries.
            %
            % The original point object is modified.
            %
            % Note:
            %   The point must not initially be at the origin.


            % Calculate the radial unit vector.
            u = obj.getVector / obj.getRadialLength;


            % Apply the prescribed radial displacement.
            obj.x = obj.x + deltaR * u(1);
            obj.y = obj.y + deltaR * u(2);

        end


        %% Non-destructive displacement methods

        function newObj = getMoveX(obj, varargin)
            % GETMOVEX creates a copy of the current point
            % displaced along the x-axis.
            %
            % Syntax:
            %   newObj = obj.getMoveX(deltaX)
            %
            % Input:
            %   deltaX : Displacement along the x-axis.
            %
            % Output:
            %   newObj : Independent displaced point object.
            %
            % The original point remains unchanged.
            % All existing properties are copied.


            % Create an independent copy of the original point.
            newObj = copy(obj);


            % Apply the displacement to the copied point.
            newObj.moveX(varargin{:});

        end


        function newObj = getMoveY(obj, varargin)
            % GETMOVEY creates a copy of the current point
            % displaced along the y-axis.
            %
            % Syntax:
            %   newObj = obj.getMoveY(deltaY)
            %
            % Input:
            %   deltaY : Displacement along the y-axis.
            %
            % Output:
            %   newObj : Independent displaced point object.
            %
            % The original point remains unchanged.
            % All existing properties are copied.


            % Create an independent copy of the original point.
            newObj = copy(obj);


            % Apply the displacement to the copied point.
            newObj.moveY(varargin{:});

        end


        function newObj = getMoveXY(obj, varargin)
            % GETMOVEXY creates a copy of the current point
            % displaced in both Cartesian coordinate directions.
            %
            % Syntax:
            %   newObj = obj.getMoveXY(deltaX, deltaY)
            %
            % Inputs:
            %   deltaX : Displacement along the x-axis.
            %   deltaY : Displacement along the y-axis.
            %
            % Output:
            %   newObj : Independent displaced point object.
            %
            % The original point remains unchanged.
            % All existing properties are copied.


            % Create an independent copy of the original point.
            newObj = copy(obj);


            % Apply the Cartesian displacement.
            newObj.moveXY(varargin{:});

        end


        function newObj = getMoveRadial(obj, varargin)
            % GETMOVERADIAL creates a copy of the current point
            % displaced along its radial direction.
            %
            % Syntax:
            %   newObj = obj.getMoveRadial(deltaR)
            %
            % Input:
            %   deltaR : Prescribed radial displacement.
            %
            % Output:
            %   newObj : Independent radially displaced point.
            %
            % The original point remains unchanged.
            % All existing properties are copied.
            %
            % Note:
            %   The original point must not be at the origin.


            % Create an independent copy of the original point.
            newObj = copy(obj);


            % Apply the radial displacement to the copied point.
            newObj.moveRadial(varargin{:});

        end


        %% Polar coordinate methods

        function y = getAngle(obj)
            % GETANGLE calculates the polar angle of the point
            % with respect to the positive x-axis.
            %
            % Syntax:
            %   y = obj.getAngle()
            %
            % Output:
            %   y : Polar angle expressed in radians.
            %
            % Output range:
            %
            %   0 <= y < 2*pi
            %
            % The angle is measured counterclockwise from
            % the positive x-axis.
            %
            % Mathematical formulation:
            %
            %   theta = mod(atan2(y,x), 2*pi)
            %
            % The atan2 function correctly determines the
            % angular position in all four quadrants.
            %
            % The mod function converts negative angles into
            % the corresponding positive angular range.
            %
            % Examples:
            %
            %   Point ( 1, 0) : 0
            %   Point ( 0, 1) : pi/2
            %   Point (-1, 0) : pi
            %   Point ( 0,-1) : 3*pi/2
            %
            % Note:
            %   The polar angle at the origin is geometrically
            %   undefined, although MATLAB returns zero.


            % Calculate and wrap the polar angle to [0, 2*pi).
            y = mod(atan2(obj.y, obj.x), 2*pi);

        end

    end

end