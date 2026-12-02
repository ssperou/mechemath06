function wave_string_simulation(vidflag,mode_num)
    % saves animation if vidflag is true, 1
    arguments
        vidflag (1,1) double = 0;
        mode_num (1,:) double = 4;
    end
    num_masses = 200;
    total_mass = 10;
    tension_force = 2;
    string_length = 20;
    damping_coeff = 0.0001;
    dx = string_length/(num_masses+1);
    % amplitude_Uf = 0.5;
    % pulse params
    pulse_width = 0.2;
    pulse_height = 0.5;

    %calc
    wave_speed = sqrt(tension_force*string_length/total_mass);
    
    %choose mode shape to animate
    mode_num = 1;

    %list of x points (including the two endpoints)
    xlist = linspace(0,string_length,num_masses+2);

    %choose mode shape to animate
    % mode_num = 1;

    %functions zero for initial struct
    Uf_func = @(t_in) triangle_pulse(t_in,pulse_width,pulse_height);
    dUfdt_func = @(t_in) triangle_pulse_derivative(t_in,pulse_width,pulse_height);

    % Uf_func = @(t_in) amplitude_Uf*cos(omega_Uf*t_in);
    % dUfdt_func = @(t_in) -omega_Uf*amplitude_Uf*sin(omega_Uf*t_in);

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
    
    %modal calcs
    [M_mat,K_mat] = construct_2nd_order_matrices(string_params);
    [Ur_mat,lambda_mat] = eig(K_mat,M_mat);
    omega_n = sqrt(diag(lambda_mat));
    [omega_n,i] = sort(omega_n);
    Ur_mat = Ur_mat(:,i);

    mode_shape = Ur_mat(:,mode_num);
    omega_Uf = omega_n(mode_num);
    % forcing func calcs
    %Uf_func = @(t_in) amplitude_Uf*cos(omega_Uf*t_in);
    %dUfdt_func = @(t_in) -omega_Uf*amplitude_Uf*sin(omega_Uf*t_in);

    string_params.Uf_func = Uf_func;
    string_params.dUfdt_func = dUfdt_func;

    %load string_params into rate function
    my_rate_func = @(t_in,V_in) string_rate_func01(t_in,V_in,string_params);

    %initial conditions
    U0 = zeros(num_masses,1); % initial displacement for each mass
    dUdt0 = zeros(num_masses,1);
    V0 = [U0;dUdt0];
    
    t_end = 2.5*string_length/wave_speed;
    tspan = linspace(0,t_end,150);

    % run the integration
    [tlist,Vlist] = ode45(my_rate_func, tspan, V0);

    % extract displacement from Vlist
    % Vlist is [u1 u2 u3... u1* u2* u3*]
    Ulist = Vlist(:,1:num_masses)'; % make vertical
 

    %your code to generate an animation of the system
    % save as video if vidflag true
    if vidflag
        mypath1 = 'C:\Users\sli2\OneDrive - Olin College of Engineering\MechE Math\mechemath06';
        % C:\Users\sli2\OneDrive - Olin College of Engineering\MechE Math\mechemath06
        % C:\Users\ssperou\OneDrive - Olin College of Engineering\1. FA26\MechE Math\Assignment 06
        fname = sprintf('wave_mode%d_animation.avi', mode_num);
        input_fname = [mypath1, fname];
    
        %create a videowriter, which will write frames to the animation file
        writerObj = VideoWriter(input_fname);
        open(writerObj); %must call open before writing any frames
    end
    

    % initialize the current figure and save as object
    fig1 = figure(1);
    clf

    % forces the video to be high-quality
    set(fig1,'units','pixels','position',[0 0 1440 1080]);
    
    % y axis max
    ydata = 1;

    % %%%%%% subplots of predicted mode shape vs animation
    % subplot(2,1,2) % bottom plot of predicted shape
    % mode_shape_plot = [0;mode_shape;0];
    % hold on
    % plot(xlist,mode_shape_plot,'r-o','LineWidth',2,'MarkerFaceColor','r', 'MarkerSize',0.5);
    % idx = [2,3,4,5];
    % plot(xlist(idx),mode_shape_plot(idx),'o','MarkerSize',12,'MarkerFaceColor','r','MarkerEdgeColor','r')
    % axis equal;
    % axis([xlist(1)-1,xlist(end)+1,-ydata,ydata]);
    % xlabel("$X$ Position (-)",Interpreter="latex");
    % ylabel("$Y$ Position (-)",Interpreter="latex");
    % title(sprintf('Predicted Mode Shape, Mode %d',mode_num),'Interpreter', 'latex','FontSize', 13);
    % set(gca,'TickLabelInterpreter','latex');
    % grid on;
    % 
    % subplot(2,1,1) % top plot of animation of string

    % initialize plot
    string_plot_struct = initialize_plot(xlist,ydata);
    title('Traveling Wave Animation','Interpreter','latex','FontSize',13);
    fontsize(scale=2);
   
    for j = 1:length(tlist)
        
        % extract displacement of masses
        U = Ulist(:,j);
        
        % displacement of actuator
        Uf = Uf_func(tlist(j));

        % draw strings
        update_string_plot(string_plot_struct,xlist,U,Uf);
        
        % theoretical pulse position
        x_track = string_length-wave_speed*tlist(j)+0.5*pulse_width*wave_speed;
        
        % reflect tracking line at endpoints
        x_track = mod(x_track,2*string_length);

        if x_track > string_length
            x_track = 2*string_length-x_track;
        end

        % update tracking line
        
        title(sprintf('Traveling Wave Animation: t = %.2f s',tlist(j)),'Interpreter','latex','FontSize',13);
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
                                'MarkerFaceColor','k','MarkerSize',3);
   
    axis equal;
    grid on;
    axis([xdata(1)-1,xdata(end)+1 -ydata,ydata]);
    xlabel("$X$ Position (-)", Interpreter="latex");
    ylabel("$Y$ Position (-)", Interpreter="latex");
    title("Vibrating String: Basic Animation", Interpreter="latex")
    set(gca,'TickLabelInterpreter','latex')
    

end

function update_string_plot(string_plot_struct,xdata,U,Uf)
    % position of wall, masses, actuator/endpoint
    checkpoints = [0; U; Uf];

    % update strings
    set(string_plot_struct.strings, 'xdata', xdata, 'ydata',checkpoints);

    % update masses
    set(string_plot_struct.masses, 'xdata', xdata(2:end-1), 'ydata', U);
end