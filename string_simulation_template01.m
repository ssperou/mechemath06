function string_simulation_template01(vidflag)
    % saves animation if vidflag is true, 1
    arguments
        vidflag (1,:) double = 0;
    end
    num_masses = 4;
    total_mass = 10;
    tension_force = 2;
    string_length = 20;
    damping_coeff = 0.01;

    dx = string_length/(num_masses+1);

    amplitude_Uf = 1;
    

    %list of x points (including the two endpoints)
    xlist = linspace(0,string_length,num_masses+2);

    Uf_func = @(t_in) amplitude_Uf*cos(omega_Uf*t_in);
    dUfdt_func = @(t_in) -omega_Uf*amplitude_Uf*sin(omega_Uf*t_in);

    %generate the struct
    string_params = struct();
    string_params.n = num_masses;
    string_params.M = total_mass;
    string_params.Uf_func = Uf_func;
    string_params.dUfdt_func = dUfdt_func;
    string_params.Tf = tension_force;
    string_params.L = string_length;
    string_params.c = damping_coeff;
    string_params.dx = dx;

    %load string_params into rate function
    my_rate_func = @(t_in,V_in) string_rate_func01(t_in,V_in,string_params);

    %initial conditions
    U0 = zeros(num_masses,1); % initial displacement for each mass
    dUdt0 = zeros(num_masses,1);
    V0 = [U0;dUdt0];
    
    tspan = [0 500];

    % run the integration
    [tlist,Vlist] = ode45(my_rate_func, tspan, V0);
   

    % Modal calcs
    [M_mat,K_mat] = construct_2nd_order_matrices(string_params);
    [Ur_mat,lambda_mat] = eig(K_mat,M_mat)
    omega_n = sqrt(diag(lambda_mat));
    [omega_n,i] = sort(omega_n);
    Ur_mat = Ur_mat(:,i);

    % mode1 = Vlist(1) + omega_Uf * Ur_mat(:, 1) * cos(omega_n(1) * tlist);
    % mode2 = Vlist(2) + omega_Uf * Ur_mat(:, 2) * cos(omega_n(2) * tlist);
    % mode3 = Vlist(3) + omega_Uf * Ur_mat(:, 3) * cos(omega_n(3) * tlist);

    % extract displacement from Vlist
    % Vlist is [u1 u2 u3... u1* u2* u3*]
    Ulist = Vlist(:,1:num_masses)'; % make vertical
    
    omega_Uf = omega_n(1);

    %your code to generate an animation of the system
    % save as video if vidflag true
    if vidflag
        mypath1 = 'C:\Users\ssperou\mechemath06\';
        fname='balls_animation.avi';
        input_fname = [mypath1, fname];
    
        %create a videowriter, which will write frames to the animation file
        writerObj = VideoWriter(input_fname);
        open(writerObj); %must call open before writing any frames
    end

    % initialize the current figure and save as object
    fig1 = figure(1);
    clf

   
    
    % forces the video to be high-quality
    set(fig1,'units','pixels','position',[0 0 1440 1080])
    
    % y axis max
    ydata = 5;

    % initialize plot
    string_plot_struct = initialize_plot(xlist,ydata);
   
    for j = 1:length(tlist)
        
        
        % extract displacement of masses
        U = Ulist(:,j);
        
        % displacement of actuator
        % Uf = Uf_func(tlist(j));
        Uf = Uf_func(tlist(j));

        % draw strings
        update_string_plot(string_plot_struct,xlist,U,Uf);

        drawnow;

        if vidflag
            %capture a frame (what is currently plotted)
            current_frame = getframe(fig1);
            %write the frame to the video
            writeVideo(writerObj,current_frame);
            
        end
    end
   
    if vidflag
        close(writerObj);
    end


end

function string_plot_struct = initialize_plot(xdata, ydata)
    string_plot_struct = struct();
    dist = zeros(size(xdata));


    % plot strings
    string_plot_struct.strings = plot(xdata,dist,'k-','LineWidth',2);

    hold on;

    %plot masses
    string_plot_struct.masses = plot(xdata(2:end-1),dist(2:end-1),'ko',...
                                'MarkerFaceColor','k','MarkerSize',12);
   
    axis equal;
    axis([xdata(1)-1,xdata(end)+1 -ydata,ydata]);
    xlabel("$X$ Position (-)", Interpreter="latex");
    ylabel("$Y$ Position (-)", Interpreter="latex");
    title("Vibrating String: Basic Animation", Interpreter="latex")
    set(gca,'TickLabelInterpreter','latex')
    fontsize(scale=2);

end

function update_string_plot(string_plot_struct,xdata,U,Uf)
    % position of wall, masses, actuator/endpoint
    checkpoints = [0; U; Uf];

    % update strings
    set(string_plot_struct.strings, 'xdata', xdata, 'ydata',checkpoints);

    % update masses
    set(string_plot_struct.masses, 'xdata', xdata(2:end-1), 'ydata', U);
end