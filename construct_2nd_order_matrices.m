%build the mass and stiffness matrices that describe the 2nd order system.
%INPUTS
%string_params: a struct containing the system parameters describing the string
% string_params.n: number of masses
% string_params.M: total mass attached to the string
% string_params.Uf_func: function describing motion of end point
% string_params.dUfdt_func: time derivative of Uf
% string_params.Tf: %tension in string
% string_params.L: %length of string
% string_params.c: %damping coefficient
% string_params.dx: %horizontal spacing between masses
%OUTPUTS
%M_mat: the n x n mass (inertia) matrix
%K_mat: the n x n stiffness matrix
function [M_mat,K_mat] = construct_2nd_order_matrices(t,V,string_params)
    n = string_params.n; %number of masses
    M = string_params.M; %total mass attached to the string
    Uf_func = string_params.Uf_func; %function describing motion of end point
    dUfdt_func = string_params.dUfdt_func; %time derivative of Uf
    Tf = string_params.Tf; %tension in string
    L = string_params.L; %length of string
    c = string_params.c; %damping coefficient
    dx = string_params.dx; %horizontal spacing between masses
    
    %unpack state variable
    U = V(1:n);
    dUdt = V((n+1):(2*n));
    Uf = Uf_func(t);
    dUfdt = dUfdt_func(t);
    

    % boundary conditions
    

    %compute acceleration
    mi = M/n; %mass of one ball
    I = eye(n); %identity matrix
    M_mat = mi*I; %convert to matrix
    K = Tf/dx; %k value
    
    %goes around the matrix in sequential order (I think)
    X = circshift(I, [1,0]) -2*I + circshift(I, [0,1]) 
    
    % disconnect first and last mass from each other
    X(end,1) = 0;
    X(1,end) = 0;

    K_mat = K*X;
    % XU = X * U
    % XUd = X*dUdt;
    % 
    % % actuator position and velocity
    % Bu = zeros(n,1);
    % Bu_dt = zeros(n,1);
    % Bu(end) = Uf;
    % Bu_dt(end) = dUfdt;
    % 
    % B = (Tf/dx)*(XU+Bu); %Full expression
    % b = c/dx;
    % C = b *(XUd + Bu_dt);
    % 
    % % solve for MIU** = B+C, so 
    % d2Udt2 = MI\(B + C);
    % 
    % %assemble state derivative
    % dVdt = [dUdt;d2Udt2];
end