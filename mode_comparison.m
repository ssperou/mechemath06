function mode_comparison()
    mode_num = 2;

    num_masses = 4;
    total_mass = 10;
    tension_force = 2;
    string_length = 20;
    damping_coeff = 0.01;

    masses_compare = [4 10 50 100];

   

    % calcs for continious 
    
    x = linspace(0, string_length, 500); % how many points in cont shape
    Xn_cont = sin((pi*mode_num*x)/string_length);
    
    
    % figure('Units','pixels','Position',[100 100 1400 900]);
    figure()
    
    hold on;

    % calcs for discrete
    for i = 1:length(masses_compare)
        subplot(2,2,i)
        plot(x,Xn_cont,'k-','LineWidth',5,'DisplayName','Continuous mode shape');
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
        mode_shape=mode_shape/max(abs(mode_shape));

        % check if plots are same sign
        if Ur_mat(end,mode_num)*mode_shape(mode_num,end) < 0
            mode_shape = -mode_shape;
        end
        mode_shape_plot = [0;mode_shape;0];
        hold on;
        plot(xdiscrete,mode_shape_plot,'m-o','LineWidth',2,'MarkerSize',3,'DisplayName',sprintf('Discrete mode shape'));
        grid on;
        axis([xdiscrete(1)-1,xdiscrete(end)+1,-2,2]);
        xlabel("$X$ Position (-)",Interpreter="latex");
        ylabel("$Y$ Position (-)",Interpreter="latex");
        title(sprintf('Mode Shape: %d Masses',num_masses),'Interpreter','latex','FontSize',15);
        legend('Interpreter','latex','FontSize',10);

        set(gca,'TickLabelInterpreter','latex','FontSize',12);
    end
    t = sgtitle('Continuous vs. Discrete Mode Shapes, Varying Num. of Masses','FontSize',20);
    set(t, 'Interpreter','latex')
end