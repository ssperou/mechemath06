function mode_comparison()
    mode_num = 2;

    num_masses = 4;
    total_mass = 10;
    tension_force = 2;
    string_length = 20;
    damping_coeff = 0.01;
    dx = string_length/(num_masses+1);

    masses_compare = [4 50 100 500];
    colors = []

   

    % calcs for continious 
    x = linspace(0, string_length, 500); % how many points in cont shape
    Xn_cont = sin((pi*mode_num*x)/string_length);

    figure();
    plot(x,Xn_cont,'k-','LineWidth',2.5,'DisplayName','Continuous mode shape');
    hold on;

    % calcs for discrete
    for i = 1:length(masses_compare)
        %list of x points (including the two endpoints)
        xlist = linspace(0,string_length,num_masses+2);
        
        %modal calcs
        num_masses = masses_compare(i);

        dx = string_length/(num_masses+1);

        Uf_func = @(t_in) 0;
        dUfdt_func = @(t_in) 0;
        string_params = struct();
        string_params.n = num_masses;
        string_params.M = total_mass;
        string_params.Uf_func = Uf_func;
        string_params.dUfdt_func = dUfdt_func;
        string_params.Tf = tension_force;
        string_params.L = string_length;
        string_params.c = damping_coeff;
        string_params.dx = dx;

        [M_mat,K_mat] = construct_2nd_order_matrices(string_params);
        [Ur_mat,lambda_mat] = eig(K_mat,M_mat);
        omega_n = sqrt(diag(lambda_mat));
        [omega_n,j] = sort(omega_n);
        Ur_mat = Ur_mat(:,j);
        mode_shape = Ur_mat(:,mode_num);
        xdiscrete = linspace(0,string_length,num_masses+2);

        % check if plots are same sign
        if Ur_mat(end,mode_num)*mode_shape(mode_num,end) < 0
            mode_shape = -mode_shape;
        end
        mode_shape_plot = [0;mode_shape;0];
        hold on;
        plot(xdiscrete,mode_shape_plot,'r-o','LineWidth',2,'MarkerFaceColor','r', 'MarkerSize',2);

    end
    

end