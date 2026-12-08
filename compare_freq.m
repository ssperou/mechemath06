function compare_freq()
    
    max_nmass = 500;
    mode_num = 1;
    error = zeros(1, max_nmass);
    mass_list = [5, 50, 100, 200, 250, 500];
    
    wn_disc = zeros(1, length(mass_list));
    wn_cont = zeros(1, length(mass_list));


    for i = 1:length(mass_list)
        num_masses = mass_list(i);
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
        omega_n = sqrt(abs(diag(lambda_mat)));
        [omega_n,j] = sort(omega_n);
        wn_disc(i) = omega_n(1);

       % calc wn for continous
        c = sqrt(tension_force/(total_mass/string_length));
        wn_cont(i) = c*pi*1/string_length;
        
    end

    error = abs(wn_disc - wn_cont);
    %figure(1);
    %semilogy(mass_list, error, '.', 'MarkerSize',9);
    figure(1);
    plot(mass_list,wn_disc, 'r.-', 'DisplayName','Discrete Freq.', 'MarkerSize',15)
    hold on;
    grid on;
    plot(mass_list, wn_cont, 'b.-', 'DisplayName','Continuous Freq.','MarkerSize',15)
    xlabel("Mode Shape Index (-)",Interpreter="latex");
    ylabel("Frequency, $w_n$ (-)",Interpreter="latex");
    legend('location','best','Interpreter','latex','FontSize',14);

    set(gca,'TickLabelInterpreter','latex','FontSize',12);
    title(sprintf(('Continuous vs. Discrete Frequency Comparison, %d Masses'),max_nmass),'Interpreter','latex','FontSize',20);
   
end 