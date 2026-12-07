function approx_error()
    mode_num = 2;
    max_nmass = 200;
    error = zeros(1, max_nmass);

    for i = mode_num:max_nmass
        num_masses = i;
        total_mass = 10;
        tension_force = 2;
        string_length = 20;
        damping_coeff = 0.01;
        dx = string_length/(num_masses+1);

             
        % calc wn for discrete
        string_params = struct();
        string_params.n = num_masses;
        string_params.M = total_mass;
        string_params.Tf = tension_force;
        string_params.L = string_length;
        string_params.c = damping_coeff;
        string_params.dx = dx;

        [M_mat,K_mat] = construct_2nd_order_matrices(string_params);
        [Ur_mat,lambda_mat] = eig(K_mat,M_mat);
        omega_n = sqrt(diag(lambda_mat));
        [omega_n,j] = sort(omega_n);
        wn_disc = omega_n(mode_num);

       % calc wn for continous
        c = sqrt(tension_force/(total_mass/string_length));
        wn_cont = c*pi*mode_num/string_length;

        error(i) = abs(wn_disc - wn_cont);
        
    end
    semilogy(1:num_masses, error, '.', 'MarkerSize',9);
    grid on;
    xlabel("Number of Masses (-)",Interpreter="latex");
    ylabel("Error (-)",Interpreter="latex");
    legend('$|\omega_{n_{discrete}} - \omega_{n_{continuous}}|$','Interpreter','latex','FontSize',15);

    set(gca,'TickLabelInterpreter','latex','FontSize',12);
    title('Approximation Error for Mode Shape Frequency','Interpreter','latex','FontSize',20);
   
end 