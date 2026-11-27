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
function [M_mat,K_mat] = construct_2nd_order_matrices(string_params)
    n = string_params.n; %number of masses
    M = string_params.M; %total mass attached to the string
    Tf = string_params.Tf; %tension in string
    dx = string_params.dx; %horizontal spacing between masses

    %compute acceleration
    mi = M/n; %mass of one ball
    I = eye(n); %identity matrix
    M_mat = mi*I; %convert to matrix
    K = Tf/dx; %k value
    
    %goes around the matrix in sequential order (I think)
    X = circshift(I, [1,0]) -2*I + circshift(I, [0,1]); 
    
    % disconnect first and last mass from each other
    X(end,1) = X(1,end)-1;
    X(1,end) = X(end,1)-1;

    K_mat = -K*X;
 
end