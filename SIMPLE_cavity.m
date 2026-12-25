function [T, u, v, p, XX, YY] = SIMPLE_cavity( param )

% Natural convection buoyancy driven cavity in 2D
% Uses unsteady SIMPLE scheme on collocated finite volume mesh
% Contains ghost cells for boundary conditions



% -------------------------------- Mesh -------------------------------

% Number of internal nodes (no including ghost nodes)
nx = param.nx;
ny = param.ny;
dx = param.Lx / nx;
dy = param.Ly / ny;

% With ghost nodes
nxGhost = param.nx + 2;
nyGhost = param.ny + 2;

% Index set when iterating internal cells
iInternal = 2:nxGhost-1;
jInternal = 2:nyGhost-1;

% Iterating over interal faces in each normal direction (not including boundary faces)
iInternal_xFaces = 3:nxGhost-1;
jInternal_xFaces = 2:nyGhost-1;

iInternal_yFaces = 2:nxGhost-1;
jInternal_yFaces = 3:nyGhost-1;

% Coordinate arrays
mx = (-dx/2) : dx : (param.Lx+dx/2);
my = (-dy/2) : dy : (param.Ly+dy/2);
XX = zeros(nxGhost, nyGhost);
YY = zeros(nxGhost, nyGhost);
for j = 1:nyGhost
    for i = 1:nxGhost
	    XX(i,j) = mx(i);
	    YY(i,j) = my(j);
    end
end



% ------------------------- Initial Conditions ------------------------

isImplicitEnergyEquation = strcmpi( param.Temp_time_scheme, 'FBT') || strcmpi( param.Temp_time_scheme, '3BT') || strcmpi( param.Temp_time_scheme, 'CN');

fields.u 	            = zeros(nxGhost, nyGhost);
fields.u_old            = fields.u ;
fields.u_prevTime 	    = fields.u ;
fields.u_prevprevTime   = fields.u ;

fields.v 	           = zeros(nxGhost, nyGhost);
fields.v_old           = fields.v;
fields.v_prevTime      = fields.v;
fields.v_prevprevTime  = fields.v;

fields.T 	            = ( param.Th + param.Tc ) / 2 * ones(nxGhost, nyGhost);
fields.T_old           = fields.T;
fields.T_prevTime      = fields.T;
fields.T_prevprevTime  = fields.T;

% Node/face grid layout:
%  | g || o | o | o | o || g |
%  g  - ghost node
%  o  - internal fluid node
%  |  - cell face
%  || - boundary cell face

% Indexing convention:
%  node P - (i  , j)
%  face e - (i+1, j)
%  face w - (i  , j)
% Same applies for j direction

fields.u_faceFlux      = zeros(nxGhost+1, nyGhost  );
fields.v_faceFlux      = zeros(nxGhost  , nyGhost+1);

fields.p 	           = zeros(nxGhost, nyGhost);
fields.pcorr           = zeros(nxGhost, nyGhost);

% Coefficient arrays (LHS)
aPuInv          = zeros(nxGhost, nyGhost);

coeffs_U.aP = zeros(nxGhost, nyGhost);
coeffs_U.aN = zeros(nxGhost, nyGhost);
coeffs_U.aE = zeros(nxGhost, nyGhost);
coeffs_U.aS = zeros(nxGhost, nyGhost);
coeffs_U.aW = zeros(nxGhost, nyGhost);

coeffs_P.aP = zeros(nxGhost, nyGhost);
coeffs_P.aN = zeros(nxGhost, nyGhost);
coeffs_P.aE = zeros(nxGhost, nyGhost);
coeffs_P.aS = zeros(nxGhost, nyGhost);
coeffs_P.aW = zeros(nxGhost, nyGhost);

% Source terms (RHS)
Qu 	        = zeros(nxGhost, nyGhost);  
Qv 	        = zeros(nxGhost, nyGhost); 
Qp          = zeros(nxGhost, nyGhost);


if isImplicitEnergyEquation
    coeffs_T.aP = zeros(nxGhost, nyGhost);
    coeffs_T.aN = zeros(nxGhost, nyGhost);
    coeffs_T.aE = zeros(nxGhost, nyGhost);
    coeffs_T.aS = zeros(nxGhost, nyGhost);
    coeffs_T.aW = zeros(nxGhost, nyGhost);

    QT          = zeros(nxGhost, nyGhost);
end





% ---------------------------   Solver --------------------------------

tic

% Time loop
diverged = false;
t = 0;
timestep = 0;
while t < param.tmax
    t = t + param.dt;
    timestep = timestep + 1;


    % Outer iterations
    for m = 1:param.Outer_maxIter
    

        % ------------------ Construct Momentum Equations ---------------------
  
        [coeffs_U, Qu, Qv, aPuInv] = ConstructMomentumEquations( coeffs_U, Qu, Qv, aPuInv, fields, param, dx, dy, iInternal, jInternal, param.Mom_time_scheme );


    
        

        % --------------------- Solve Momentum Equations ----------------------
        
        fields.u = GaussSeidel( fields.u, coeffs_U.aP, coeffs_U.aN, coeffs_U.aS, coeffs_U.aE, coeffs_U.aW, Qu, nxGhost, nyGhost, param.Inner_Mom_maxIter, param.Inner_Mom_tol, 'walls' );

        fields.v = GaussSeidel( fields.v, coeffs_U.aP, coeffs_U.aN, coeffs_U.aS, coeffs_U.aE, coeffs_U.aW, Qv, nxGhost, nyGhost, param.Inner_Mom_maxIter, param.Inner_Mom_tol, 'walls' );

  
    


        % ------------------- Construct Pressure Equation ---------------------

        fields.u_faceFlux = UpdateFaceFluxes_x( fields.u_faceFlux, fields.u, fields.p, aPuInv, dx, iInternal_xFaces, jInternal_xFaces );
        fields.v_faceFlux = UpdateFaceFluxes_y( fields.v_faceFlux, fields.v, fields.p, aPuInv, dy, iInternal_yFaces, jInternal_yFaces );

        [coeffs_P, Qp] = ConstructPressureEquation( coeffs_P, Qp, fields.u_faceFlux, fields.v_faceFlux, dx, dy, aPuInv, iInternal, jInternal );


    
        
    
        % --------------- Solve Pressure Correction Equation ------------------
    
        fields.pcorr = GaussSeidel( fields.pcorr, coeffs_P.aP, coeffs_P.aN, coeffs_P.aS, coeffs_P.aE, coeffs_P.aW, Qp, nxGhost, nyGhost, param.Inner_Pres_maxIter, param.Inner_Pres_tol, 'zeroGradient' );
        fields.pcorr = fields.pcorr - fields.pcorr(2, 2);


    

    
        % ------------------ Correct Velocities and Pressure ------------------
            
        fields.p = CorrectPressure( fields.p, fields.pcorr, param.Pres_relax );

        [fields.u, fields.v] = CorrectNodalVelocities( fields.u, fields.v, fields.pcorr, aPuInv, dx, dy, iInternal, jInternal );

        fields.u_faceFlux = CorrectFaceFluxes_x( fields.u_faceFlux, fields.pcorr, aPuInv, dx, iInternal_xFaces, jInternal_xFaces );
        fields.v_faceFlux = CorrectFaceFluxes_y( fields.v_faceFlux, fields.pcorr, aPuInv, dy, iInternal_yFaces, jInternal_yFaces );

    


        % -------------- Implicit Energy Equation Time Schemes ----------------

        if isImplicitEnergyEquation


            % --------------------- Construct Energy Equation ---------------------

            [coeffs_T, QT] = ConstructImplicitEnergyEquation( coeffs_T, QT, fields, param, dx, dy, iInternal, jInternal, param.Temp_time_scheme );




            % ----------------------- Solve Energy Equation -----------------------

            fields.T = GaussSeidel( fields.T, coeffs_T.aP, coeffs_T.aN, coeffs_T.aS, coeffs_T.aE, coeffs_T.aW, QT, nxGhost, nyGhost, param.Inner_Temp_maxIter, param.Inner_Temp_tol, 'temperature', param.Th, param.Tc );


        end




        % ----------------------- Convergence Residuals -----------------------
    
        % Momentum residuals
        uResidual = TransportEquationResidual(fields.u, coeffs_U, Qu, iInternal, jInternal);
        vResidual = TransportEquationResidual(fields.v, coeffs_U, Qv, iInternal, jInternal);

        % Continuity residual
        continuityResidual = ContinuityEquationResidual( fields.u_faceFlux, fields.v_faceFlux, dx, dy, nx, ny, iInternal, jInternal);
        if ( m == 1 ) && ( timestep == 1 )
            if continuityResidual ~= 0
                continuityResidualInitial = continuityResidual;
            else 
                continuityResidualInitial = 1;
            end
        end
        continuityResidual = continuityResidual / continuityResidualInitial;


        % Energy equation residual
        if isImplicitEnergyEquation
            TResidual = TransportEquationResidual(fields.T, coeffs_T, QT, iInternal, jInternal);
        else
            TResidual = 0;
        end

        % Check convergence
        if (    continuityResidual < param.Outer_Pres_tol ...
             && uResidual < param.Outer_Mom_tol ...
             && vResidual < param.Outer_Mom_tol ...
             && TResidual < param.Outer_Temp_tol )
            break;
        end

        % Check for divergence
        if ( ~isfinite( [continuityResidual, uResidual, vResidual, TResidual] ) )
            diverged = true;
            break;
        end


        % --------------------- Advance Outer Iterations ----------------------
        fields.u_old = fields.u;
        fields.v_old = fields.v;
        fields.T_old = fields.T;
    

    end % outer iterations


   % -------------- Explicit Energy Equation Time Schemes ----------------
        
    if ~isImplicitEnergyEquation

        fields.T = UpdateEnergyEquationExplicit( fields.T, fields, param, dx, dy, iInternal, jInternal, 'temperature', param.Th, param.Tc );

    end


    % ----------------------- Solution Monitoring -------------------------

	fprintf('Time Step %d; time %7.3e s; \n', timestep, t );	
	fprintf('   SIMPLE reached residuals (%7.3e, %7.3e, %7.3e, %7.3e) in %d iterations; \n', uResidual, vResidual, continuityResidual, TResidual, m );	

    if mod( timestep, param.animationTimeInterval ) == 0

        XXT = TransformBoundaries( XX );
        YYT = TransformBoundaries( YY );
        uT  = TransformBoundaries( fields.u );
        vT  = TransformBoundaries( fields.v );
        TT  = TransformBoundaries( fields.T );

	    hFig = figure(1);

        subplot(1,2,1);
        PlotSmoothContour( XXT, YYT, sqrt(uT.^2 + vT.^2), "Velocity Magnitude" );
        colormap( gca, turbo );
        OverlayStreamlines( XXT, YYT, uT, vT );

        subplot(1,2,2);
        PlotSmoothContour( XXT, YYT, TT, "Temperature" );
        colormap( gca, turbo );

        drawnow;

    end


    % ---------------- Pseudo-time steady state check -------------------

    if ( param.pseudoTransientTol ~= 0 )

        uPseudoTimeResidual = PseudoTimeResidual(fields.u, fields.u_prevTime, param.dt, nx, ny, iInternal, jInternal);
        vPseudoTimeResidual = PseudoTimeResidual(fields.v, fields.v_prevTime, param.dt, nx, ny, iInternal, jInternal);
        TPseudoTimeResidual = PseudoTimeResidual(fields.T, fields.T_prevTime, param.dt, nx, ny, iInternal, jInternal);

        if ( timestep == 1 )
            if uPseudoTimeResidual ~= 0
                uPseudoTimeResidualInitial = uPseudoTimeResidual;
            else 
                uPseudoTimeResidualInitial = 1;
            end

            if vPseudoTimeResidual ~= 0
                vPseudoTimeResidualInitial = vPseudoTimeResidual;
            else 
                vPseudoTimeResidualInitial = 1;
            end

            if TPseudoTimeResidual ~= 0
                TPseudoTimeResidualInitial = TPseudoTimeResidual;
            else 
                TPseudoTimeResidualInitial = 1;
            end
        end
        uPseudoTimeResidual = uPseudoTimeResidual / uPseudoTimeResidualInitial;
        vPseudoTimeResidual = vPseudoTimeResidual / vPseudoTimeResidualInitial;
        TPseudoTimeResidual = TPseudoTimeResidual / TPseudoTimeResidualInitial;
    
        fprintf('   Pseudo transient residuals (%7.3e, %7.3e, %7.3e); \n', uPseudoTimeResidual, vPseudoTimeResidual, TPseudoTimeResidual );	    
    
        if (    uPseudoTimeResidual < param.pseudoTransientTol ...
             && vPseudoTimeResidual < param.pseudoTransientTol ...
             && TPseudoTimeResidual < param.pseudoTransientTol )
            break;
        end

    end



    % ---------------------- Advance In Time ----------------------------

    fields.u_prevprevTime = fields.u_prevTime;
    fields.v_prevprevTime = fields.v_prevTime;
    fields.T_prevprevTime = fields.T_prevTime;

    fields.u_prevTime = fields.u;
    fields.v_prevTime = fields.v;
    fields.T_prevTime = fields.T;


    % Stop timestepping if diverged
    if diverged
        fprintf('Solver diverged! \n');
        break;
    end

    fprintf('\n');	


end % time loop


elapsedTime = toc;
fprintf('Elapsed time: %.4f seconds\n', elapsedTime);


% For returning from the function
T = fields.T;
u = fields.u;
v = fields.v;
p = fields.p;


end % function SIMPLE_cavity
  










% -------------------- Construct Momentum Equations -----------------------

function [coeffs_U, Qu, Qv, aPuInv] = ConstructMomentumEquations( coeffs_U, Qu, Qv, aPuInv, fields, param, dx, dy, iInternal, jInternal, timeScheme )

    % Advection and diffusion
    coeffs_U = SetAdvectionDiffusionCoefficients( coeffs_U, fields.u, fields.v, param.visc, dx, dy, iInternal, jInternal);
    Qu       = SetAdvectionDiffusionCoefficientsDeferredCorrection( Qu, fields.u, fields.u_faceFlux, fields.v_faceFlux, dx, dy, iInternal, jInternal, param.Mom_adv_scheme);
    Qv       = SetAdvectionDiffusionCoefficientsDeferredCorrection( Qv, fields.v, fields.u_faceFlux, fields.v_faceFlux, dx, dy, iInternal, jInternal, param.Mom_adv_scheme);

    % Pressure Gradient (source term)
    for j = jInternal
        for i = iInternal

            Qu(i, j) = Qu(i, j) - ( fields.p(i+1, j) - fields.p(i-1, j) ) / ( 2 * dx );
            Qv(i, j) = Qv(i, j) - ( fields.p(i, j+1) - fields.p(i, j-1) ) / ( 2 * dy );

        end
    end


    % Buoyancy (source term)
    for j = jInternal
        for i = iInternal

            Qv(i, j) = Qv(i, j) + param.gravity * param.beta * fields.T(i, j);

        end
    end

    
    % Unsteady term
    if strcmpi( timeScheme, 'FBT')

        coeffs_U.aP = coeffs_U.aP + 1 / param.dt;
        Qu = Qu + fields.u_prevTime / param.dt;
    
        Qv = Qv + fields.v_prevTime / param.dt;

    elseif strcmpi( timeScheme, '3BT' )

        coeffs_U.aP = coeffs_U.aP + 1.5 / param.dt;
        Qu = Qu + 2   * fields.u_prevTime / param.dt ...
                - 0.5 * fields.u_prevprevTime / param.dt;
    
        Qv = Qv + 2   * fields.v_prevTime / param.dt ...
                - 0.5 * fields.v_prevprevTime / param.dt;
    end


    % Store the non-underrelaxed diagonal coefficient as this is needed 
    % in the momentum weighted interpolation and the correction.
    % Extrapolate to ghost cells which are needed in the formation
    % of the pressure correction and momentum weighted interpolation
    % We do not want to use the underrelaxed value for this
    aPuInv = 1 ./ coeffs_U.aP;
    aPuInv(1  , :  ) = 2 * aPuInv(2    , :  ) - aPuInv(3    , :    );
    aPuInv(end, :  ) = 2 * aPuInv(end-1, :  ) - aPuInv(end-2, :    );
    aPuInv(:  , 1  ) = 2 * aPuInv(:    , 2  ) - aPuInv(:    , 3    );
    aPuInv(:  , end) = 2 * aPuInv(:  , end-1) - aPuInv(:    , end-2);

    % Underrelax the equations
    Qu = Qu + coeffs_U.aP .* fields.u_old * ( 1 - param.Mom_relax ) / param.Mom_relax;
    Qv = Qv + coeffs_U.aP .* fields.v_old * ( 1 - param.Mom_relax ) / param.Mom_relax;
    coeffs_U.aP = coeffs_U.aP / param.Mom_relax;

end




% ------------ Set Advection Diffusion Equation Coefficients --------------

function coeffs = SetAdvectionDiffusionCoefficients( coeffs, u_faceFlux, v_faceFlux, visc, dx, dy, iInternal, jInternal)

    % Advection - FOU implicitly
    for j = jInternal
        for i = iInternal

            % First order upwind
            coeffs.aN(i, j) =   min(0, v_faceFlux(i, j+1)) / dy;
            coeffs.aS(i, j) = - max(0, v_faceFlux(i  , j)) / dy;
            coeffs.aE(i, j) =   min(0, u_faceFlux(i+1, j)) / dx;
            coeffs.aW(i, j) = - max(0, u_faceFlux(i  , j)) / dx;

        end
    end
    
    % Diffusion
    coeffs.aN = coeffs.aN - visc / dy^2;
    coeffs.aS = coeffs.aS - visc / dy^2;
    coeffs.aE = coeffs.aE - visc / dx^2;
    coeffs.aW = coeffs.aW - visc / dx^2;

    % Diagonal coefficient
    coeffs.aP = - (   coeffs.aN ...
                    + coeffs.aS ...
                    + coeffs.aE ...
                    + coeffs.aW ...
                  );

end




function Q = SetAdvectionDiffusionCoefficientsDeferredCorrection( Q, phi, u_faceFlux, v_faceFlux, dx, dy, iInternal, jInternal, advectionScheme)


    if strcmpi( advectionScheme, 'FOU' )

        for j = jInternal
            for i = iInternal

                Q(i, j) = 0;
    
            end
        end

    elseif strcmpi( advectionScheme, 'CDS' )

        for j = jInternal
            for i = iInternal

                FOU = 0;

                % East face
                if ( u_faceFlux(i+1, j) > 0 ) 
                    FOU = FOU + u_faceFlux(i+1, j) * phi(i, j) / dx;
                else
                    FOU = FOU + u_faceFlux(i+1, j) * phi(i+1, j) / dx;
                end

                % West face
                if ( u_faceFlux(i, j) > 0 ) 
                    FOU = FOU - u_faceFlux(i, j) * phi(i-1, j) / dx;
                else
                    FOU = FOU - u_faceFlux(i, j) * phi(i, j) / dx;
                end

                % North face
                if ( v_faceFlux(i, j+1) > 0 ) 
                    FOU = FOU + v_faceFlux(i, j+1) * phi(i, j) / dy;
                else
                    FOU = FOU + v_faceFlux(i, j+1) * phi(i, j+1) / dy;
                end

                % South face
                if ( v_faceFlux(i, j) > 0 ) 
                    FOU = FOU - v_faceFlux(i, j) * phi(i, j-1) / dy;
                else
                    FOU = FOU - v_faceFlux(i, j) * phi(i, j) / dy;
                end

                CDS = u_faceFlux(i+1, j) * ( phi(i+1, j) + phi(i  , j) ) / (2 * dx) ...
                    - u_faceFlux(i  , j) * ( phi(i  , j) + phi(i-1, j) ) / (2 * dx) ...
                    ...
                    + v_faceFlux(i, j+1) * ( phi(i, j+1) + phi(i, j  ) ) / (2 * dy) ...
                    - v_faceFlux(i, j  ) * ( phi(i, j  ) + phi(i, j-1) ) / (2 * dy);
        
        
                Q(i, j) = FOU - CDS;
    
            end
        end

    elseif strcmpi( advectionScheme, 'SOU' )

        for j = jInternal
            for i = iInternal
        
                % Use CDS in cases where stencil goes out of bounds
                % out of bounds
                FOU = 0;
                SOU = 0;

                % East face
                if ( u_faceFlux(i+1, j) > 0 ) 
                    FOU = FOU + u_faceFlux(i+1, j) * phi(i, j) / dx;
                    SOU = SOU + u_faceFlux(i+1, j) * ( 1.5 * phi(i, j) - 0.5 * phi(i-1, j) ) / dx;
                else
                    FOU = FOU + u_faceFlux(i+1, j) * phi(i+1, j) / dx;
                    if i ~= iInternal(end)
                        SOU = SOU + u_faceFlux(i+1, j) * ( 1.5 * phi(i+1, j) - 0.5 * phi(i+2, j) ) / dx;
                    else
                        SOU = SOU + u_faceFlux(i+1, j) * ( phi(i, j) + phi(i+1, j) ) / ( 2 * dx );
                    end
                end

                % West face
                if ( u_faceFlux(i, j) > 0 ) 
                    FOU = FOU - u_faceFlux(i, j) * phi(i-1, j) / dx;
                    if i ~= iInternal(1)
                        SOU = SOU - u_faceFlux(i, j) * ( 1.5 * phi(i-1, j) - 0.5 * phi(i-2, j) ) / dx;
                    else
                        SOU = SOU - u_faceFlux(i, j) * ( phi(i, j) + phi(i-1, j) ) / ( 2 * dx );
                    end
                else
                    FOU = FOU - u_faceFlux(i, j) * phi(i, j) / dx;
                    SOU = SOU - u_faceFlux(i, j) * ( 1.5 * phi(i, j) - 0.5 * phi(i+1, j) ) / dx;
                end

                % North face
                if ( v_faceFlux(i, j+1) > 0 ) 
                    FOU = FOU + v_faceFlux(i, j+1) * phi(i, j) / dy;
                    SOU = SOU + v_faceFlux(i, j+1) * ( 1.5 * phi(i, j) - 0.5 * phi(i, j-1) ) / dy;
                else
                    FOU = FOU + v_faceFlux(i, j+1) * phi(i, j+1) / dy;
                    if j ~= jInternal(end)
                        SOU = SOU + v_faceFlux(i, j+1) * ( 1.5 * phi(i, j+1) - 0.5 * phi(i, j+2) ) / dy;
                    else
                        SOU = SOU + v_faceFlux(i, j+1) * ( phi(i, j) + phi(i, j+1) ) / ( 2 * dy );
                    end
                end

                % South face
                if ( v_faceFlux(i, j) > 0 ) 
                    FOU = FOU - v_faceFlux(i, j) * phi(i, j-1) / dy;
                    if j ~= jInternal(1)
                        SOU = SOU - v_faceFlux(i, j) * ( 1.5 * phi(i, j-1) - 0.5 * phi(i, j-2) ) / dy;
                    else
                        SOU = SOU - v_faceFlux(i, j) * ( phi(i, j) + phi(i, j-1) ) / ( 2 * dy );
                    end
                else
                    FOU = FOU - v_faceFlux(i, j) * phi(i, j) / dy;
                    SOU = SOU - v_faceFlux(i, j) * ( 1.5 * phi(i, j) - 0.5 * phi(i, j+1) ) / dy;
                end


                Q(i, j) = FOU - SOU;

            end
        end

    end


end


% ------------------------ Face Flux Calculations -------------------------


% x normal face fluxes
function u_faceFlux = UpdateFaceFluxes_x( u_faceFlux, u, p, aPuInv, dx, iInternal_xFaces, jInternal_xFaces )

    % Boundary face fluxes are zero (for walls), so they don't need to
    % be set
    for j = jInternal_xFaces
            for i = iInternal_xFaces

                u_faceFlux(i, j) = 0.5 * ( u(i, j) + u(i-1, j) );

                % Add MWI
                u_faceFlux(i, j) = u_faceFlux(i, j) ...
                                 - 0.5 * ( aPuInv(i, j) + aPuInv(i-1, j) ) ...
                                 * ( ...
                                       ( p(i  , j) - p(i-1, j) ) / dx ... 
                                     - ( p(i  , j) - p(i-2, j) ) / (4 * dx) ...
                                     - ( p(i+1, j) - p(i-1, j) ) / (4 * dx) ...
                                   );
            end
    end

end



% y normal face fluxes
function v_faceFlux = UpdateFaceFluxes_y( v_faceFlux, v, p, aPuInv, dy, iInternal_yFaces, jInternal_yFaces )

    % Boundary face fluxes are zero (for walls), so they don't need to
    % be set
    for j = jInternal_yFaces
        for i = iInternal_yFaces
    
            v_faceFlux(i, j) = 0.5 * ( v(i, j) + v(i, j-1) );
    
            % Add MWI
            v_faceFlux(i, j) = v_faceFlux(i, j) ...
                             - 0.5 * ( aPuInv(i, j) + aPuInv(i, j-1) ) ...
                             * ( ...
                                   ( p(i, j  ) - p(i  , j-1) ) / dy ... 
                                 - ( p(i, j  ) - p(i  , j-2) ) / (4 * dy) ...
                                 - ( p(i, j+1) - p(i  , j-1) ) / (4 * dy) ...
                               );                  
        end
    end

end



% ---------------------- Construct Pressure Equation ----------------------

function [coeffs_P, Qp] = ConstructPressureEquation( coeffs_P, Qp, u_faceFlux, v_faceFlux, dx, dy, aPuInv, iInternal, jInternal )

    % Divergence
    for j = jInternal
        for i = iInternal
    
            Qp(i, j) = ( u_faceFlux(i+1, j) - u_faceFlux(i, j) ) / dx ...
                     + ( v_faceFlux(i, j+1) - v_faceFlux(i, j) ) / dy;
    
        end
    end


    % Laplacian
    for j = jInternal
        for i = iInternal

            coeffs_P.aE(i, j) = 0.5 * ( aPuInv(i, j) + aPuInv(i+1, j) ) / dx^2;
            coeffs_P.aW(i, j) = 0.5 * ( aPuInv(i, j) + aPuInv(i-1, j) ) / dx^2;
            coeffs_P.aN(i, j) = 0.5 * ( aPuInv(i, j) + aPuInv(i, j+1) ) / dy^2;
            coeffs_P.aS(i, j) = 0.5 * ( aPuInv(i, j) + aPuInv(i, j-1) ) / dy^2;

        end
    end
    coeffs_P.aP = - (   coeffs_P.aN ...
                      + coeffs_P.aS ...
                      + coeffs_P.aE ...
                      + coeffs_P.aW ...
                    );

end



% ------------------- Pressure and Velocity Corrections -------------------


function p = CorrectPressure( p, pcorr, Pres_relax )

    % Correct pressure
    p = p + Pres_relax * pcorr;

    % Extrapolate boundary pressure
    p(1  , :  ) = 2 * p(2    , :    )  -  p(3    , :    );
    p(end, :  ) = 2 * p(end-1, :    )  -  p(end-2, :    );
    p(:  , 1  ) = 2 * p(:    , 2    )  -  p(:    , 3    );
    p(:  , end) = 2 * p(:    , end-1)  -  p(:    , end-2);

end


function [u, v] = CorrectNodalVelocities( u, v, pcorr, aPuInv, dx, dy, iInternal, jInternal )

    for j = jInternal
        for i = iInternal

            u(i, j) = u(i, j) ...
                    - aPuInv(i, j) * ( pcorr(i+1, j) - pcorr(i-1, j) ) / ( 2 * dx );

            v(i, j) = v(i, j) ...
                    - aPuInv(i, j) * ( pcorr(i, j+1) - pcorr(i, j-1) ) / ( 2 * dy );

        end
    end

end



function u_faceFlux = CorrectFaceFluxes_x( u_faceFlux, pcorr, aPuInv, dx, iInternal_xFaces, jInternal_xFaces )

    for j = jInternal_xFaces
        for i = iInternal_xFaces

            u_faceFlux(i, j) = u_faceFlux(i, j) ...
                             - 0.5 * ( aPuInv(i, j) + aPuInv(i-1, j) ) * ( pcorr(i, j) - pcorr(i-1, j) ) / dx;

        end
    end

end




function v_faceFlux = CorrectFaceFluxes_y( v_faceFlux, pcorr, aPuInv, dy, iInternal_yFaces, jInternal_yFaces )

    for j = jInternal_yFaces
        for i = iInternal_yFaces

            v_faceFlux(i, j) = v_faceFlux(i, j) ...
                             - 0.5 * ( aPuInv(i, j) + aPuInv(i, j-1) ) * ( pcorr(i, j) - pcorr(i, j-1) ) / dy;

        end
    end

end



% ----------------------- Construct Energy Equation -----------------------

function [coeffs_T, QT] = ConstructImplicitEnergyEquation( coeffs_T, QT, fields, param, dx, dy, iInternal, jInternal, timeScheme )

    coeffs_T = SetAdvectionDiffusionCoefficients( coeffs_T, fields.u, fields.v, param.alpha, dx, dy, iInternal, jInternal );
    QT = SetAdvectionDiffusionCoefficientsDeferredCorrection( QT, fields.T_old, fields.u_old, fields.v_old, dx, dy, iInternal, jInternal, param.Temp_adv_scheme);

    % Unsteady term
    if strcmpi( timeScheme, 'FBT')

        coeffs_T.aP = coeffs_T.aP + 1 / param.dt;
        QT = QT + fields.T_prevTime / param.dt;

    elseif strcmpi( timeScheme, '3BT')

        coeffs_T.aP = coeffs_T.aP + 1.5 / param.dt;
        QT = QT + 2   * fields.T_prevTime / param.dt ...
           - 0.5 * fields.T_prevprevTime / param.dt;


    elseif strcmpi( timeScheme, 'CN')

        % Divide the implicit part by two because it is an average
        coeffs = fieldnames( coeffs_T );
        for c = 1:length(coeffs)
            coeffs_T.(coeffs{c}) = coeffs_T.(coeffs{c}) / 2;
        end
        QT = QT / 2;

        % Add explicit part (CDS)
        for j = jInternal
            for i = iInternal
    
                % CDS
                advection = fields.u_prevTime(i, j) * ( fields.T_prevTime(i+1, j) - fields.T_prevTime(i-1, j) ) / ( 2 * dx ) ...
                          + fields.v_prevTime(i, j) * ( fields.T_prevTime(i, j+1) - fields.T_prevTime(i, j-1) ) / ( 2 * dy );
    
                diffusion = param.alpha * ( ...
                                ( fields.T_prevTime(i+1, j) - 2 * fields.T_prevTime(i, j) + fields.T_prevTime(i-1, j) ) / dx^2 ...
                              + ( fields.T_prevTime(i, j+1) - 2 * fields.T_prevTime(i, j) + fields.T_prevTime(i, j-1) ) / dy^2 ...
                          );
    
                QT(i, j) = QT(i, j) +  ( - advection + diffusion ) / 2;
    
            end
        end

        % Unsteady term
        coeffs_T.aP = coeffs_T.aP + 1 / param.dt;
        QT = QT + fields.T_prevTime / param.dt;

    end
    
    
    % Underrelax the equations
    QT = QT + coeffs_T.aP .* fields.T_old * ( 1 - param.Temp_relax ) / param.Temp_relax;
    coeffs_T.aP = coeffs_T.aP / param.Temp_relax;

end



% -------------------- Explicit Update Energy Equation --------------------

function T = UpdateEnergyEquationExplicit( T, fields, param, dx, dy, iInternal, jInternal, bcs, varargin )


    % Set temperature ghost nodes
    fields.T_prevTime = SetGhostNodes( fields.T_prevTime, bcs, varargin{:} );

    % Update internal nodes
    for j = jInternal
        for i = iInternal

            % CDS
            advection = fields.u_prevTime(i, j) * ( fields.T_prevTime(i+1, j) - fields.T_prevTime(i-1, j) ) / ( 2 * dx ) ...
                      + fields.v_prevTime(i, j) * ( fields.T_prevTime(i, j+1) - fields.T_prevTime(i, j-1) ) / ( 2 * dy );

            diffusion = param.alpha * ( ...
                            ( fields.T_prevTime(i+1, j) - 2 * fields.T_prevTime(i, j) + fields.T_prevTime(i-1, j) ) / dx^2 ...
                          + ( fields.T_prevTime(i, j+1) - 2 * fields.T_prevTime(i, j) + fields.T_prevTime(i, j-1) ) / dy^2 ...
                      );

            % Explicit update
            T(i, j) = fields.T_prevTime(i, j) + param.dt * ( - advection + diffusion );

        end
    end


end



% ------------------------- Gauss-Seidel Solver ---------------------------

function phi = GaussSeidel( phi, aP, aN, aS, aE, aW, Q, nxGhost, nyGhost, maxIters, residualTol, bcs, varargin )

    iIndexSet = 2:nxGhost-1;
    jIndexSet = 2:nyGhost-1;

    for k = 1:maxIters
                
        residualTotal = 0;
    
        % Gauss-Seidel update
        for j = jIndexSet
            for i = iIndexSet
        
                residualLocal = Q(i, j) ...
                              - aP(i, j) * phi(i  , j  ) ...
                              - aN(i, j) * phi(i  , j+1) ...
                              - aS(i, j) * phi(i  , j-1) ...
                              - aE(i, j) * phi(i+1, j  ) ...
                              - aW(i, j) * phi(i-1, j  );
    
                phi(i, j) = phi(i, j) + residualLocal / aP(i, j);
    
                residualTotal = residualTotal + abs( residualLocal );
    
            end
        end
    
        % Set boundary conditions
        phi = SetGhostNodes( phi, bcs, varargin{:} );

        % Normalise by the residual of the first iteration
        if k == 1 
            if residualTotal == 0 
                residualTotal_initial = 1;
            else
                residualTotal_initial = residualTotal;
            end
        end
        residualTotal = residualTotal / residualTotal_initial;
    
        % Check convergence
        if residualTotal <= residualTol
            break;
        end
    
    end

end



% ---------------------------- Set Ghost Nodes ----------------------------


function phi = SetGhostNodes( phi, bcs, varargin )

    switch lower(bcs)
        case "walls"

            phi(1  , :  ) = - phi(2    , :    );
            phi(end, :  ) = - phi(end-1, :    );
            phi(:  , 1  ) = - phi(:    , 2    );
            phi(:  , end) = - phi(:    , end-1);

        case "zerogradient"
            
            phi(1  , :  ) = phi(2    , :    );
            phi(end, :  ) = phi(end-1, :    );
            phi(:  , 1  ) = phi(:    , 2    );
            phi(:  , end) = phi(:    , end-1);

        case "temperature"

            Thot  = varargin{1};
            Tcold = varargin{2};

            phi(1  , :  ) = - phi(2    , :    ) + 2 * Thot;
            phi(end, :  ) = - phi(end-1, :    ) + 2 * Tcold;
            phi(:  , 1  ) = phi(:    , 2    );
            phi(:  , end) = phi(:    , end-1);

    end

end



% ------------------------- Residual Calculation --------------------------

function residual = TransportEquationResidual( phi, coeffs, Q, iInternal, jInternal )

    residual = 0;
    residualNormalisation = 0;
    for j = jInternal
        for i = iInternal
                    
            residual = residual + abs( ...
                         Q(i, j) ...
                       - coeffs.aP(i, j) * phi(i, j) ...
                       - coeffs.aN(i, j) * phi(i, j+1) ...
                       - coeffs.aS(i, j) * phi(i, j-1) ...
                       - coeffs.aE(i, j) * phi(i+1, j) ...
                       - coeffs.aW(i, j) * phi(i-1, j) ...
                     );
            residualNormalisation = residualNormalisation ...
                                   + abs( coeffs.aP(i, j) * phi(i, j) );

        end
    end
    residual = residual / residualNormalisation;

end



function residual = ContinuityEquationResidual( u_faceFlux, v_faceFlux, dx, dy, nx, ny, iInternal, jInternal)

    residual = 0;
    for j = jInternal
        for i = iInternal

            localDiv = ( u_faceFlux(i+1, j) - u_faceFlux(i, j) ) / dx ...
                     + ( v_faceFlux(i, j+1) - v_faceFlux(i, j) ) / dy;

            residual = residual + abs( localDiv );

        end
    end
    residual = residual / ( nx * ny );

end



function residual = PseudoTimeResidual( phi, phi_prevTime, dt, nx, ny, iInternal, jInternal )

    residual = 0;
    for j = jInternal
        for i = iInternal

            residual = residual + abs( phi(i, j) - phi_prevTime(i, j) ) / dt;

        end
    end
    residual = residual / ( nx * ny );


end



% ----------------------- Boundary Transformation -------------------------

% Since there are no nodes on the boundaries, this function returns a copy
% of the given field where the ghost node has been moved to the boundary.
% Calculated by interpolation, assuming uniform mesh.
% Useful for visualisation.
function fieldTransformed = TransformBoundaries( field )

    fieldTransformed = field;

    fieldTransformed( 1  , :   ) = 0.5 * ( field(1  , :  ) + field(2    , :    ) );
    fieldTransformed( end, :   ) = 0.5 * ( field(end, :  ) + field(end-1, :    ) );
    % Uses the already transformed rows so that the corners land on the cavity corners
    fieldTransformed( :  , 1   ) = 0.5 * ( fieldTransformed(:, 1  ) + fieldTransformed(:, 2    ) );
    fieldTransformed( :  , end ) = 0.5 * ( fieldTransformed(:, end) + fieldTransformed(:, end-1) );

end



% ------------------------- Smooth Contour Plot ---------------------------

% Filled contour plot of a field, interpolated onto a finer grid.
% For display only, does not affect the solution.
function PlotSmoothContour( XXT, YYT, field, name )

    nPlot   = 200;  % Number of plot points in each direction
    nLevels = 50;   % Number of colour levels
    nTicks  = 4;    % Number of tick intervals along the shorter side

    [Xq, Yq] = ndgrid( linspace( XXT(1,1), XXT(end,1), nPlot ), ...
                       linspace( YYT(1,1), YYT(1,end), nPlot ) );
    F = griddedInterpolant( XXT, YYT, field, 'makima' );

    contourf( Xq, Yq, F(Xq, Yq), nLevels, 'LineColor', 'none' );
    title( name )
    axis equal tight
    colorbar
    set( gca, 'fontsize', 18, 'linewidth', 2 )

    % Same tick spacing on both axes
    xEnd     = XXT(end,1);
    yEnd     = YYT(1,end);
    tickStep = min( xEnd, yEnd ) / nTicks;
    xticks( 0:tickStep:xEnd )
    yticks( 0:tickStep:yEnd )

end



% ------------------------- Streamline Overlay ----------------------------

% Draws streamlines with direction arrows on top of the current axes.
% For display only, does not affect the solution.
function OverlayStreamlines( XXT, YYT, uT, vT )

    nPlot       = 100;      % Number of interpolation points in each direction
    density     = 1.5;      % Streamline spacing, larger gives more lines
    lineColour  = 'k';

    [Xq, Yq] = ndgrid( linspace( XXT(1,1), XXT(end,1), nPlot ), ...
                       linspace( YYT(1,1), YYT(1,end), nPlot ) );
    Fu = griddedInterpolant( XXT, YYT, uT, 'makima' );
    Fv = griddedInterpolant( XXT, YYT, vT, 'makima' );

    hold on
    % Transposed because streamslice needs meshgrid ordering
    hLines = streamslice( Xq', Yq', Fu(Xq, Yq)', Fv(Xq, Yq)', density );
    set( hLines, 'Color', lineColour, 'LineWidth', 0.75 )
    hold off

end
