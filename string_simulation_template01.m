function string_simulation_template01(vidflag,mode_num)
    % saves animation if vidflag is true, 1
    arguments
        vidflag (1,:) double = 1;
        mode_num (1,:) double = 3;
    end
    num_masses = 4;
    total_mass = 10;
    tension_force = 2;
    string_length = 20;
    damping_coeff = 0.01;

    dx = string_length/(num_masses+1);

    amplitude_Uf = 0.5;
    

    %list of x points (including the two endpoints)
    xlist = linspace(0,string_length,num_masses+2);

    %choose mode shape to animate
    % mode_num = 1;

    %functions zero for initial struct
    Uf_func = @(t_in) 0;
    dUfdt_func = @(t_in) 0;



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
    Uf_func = @(t_in) amplitude_Uf*cos(omega_Uf*t_in);
    dUfdt_func = @(t_in) -omega_Uf*amplitude_Uf*sin(omega_Uf*t_in);

    string_params.Uf_func = Uf_func;
    string_params.dUfdt_func = dUfdt_func;

    %load string_params into rate function
    my_rate_func = @(t_in,V_in) string_rate_func01(t_in,V_in,string_params);

    %initial conditions
    U0 = zeros(num_masses,1); % initial displacement for each mass
    dUdt0 = zeros(num_masses,1);
    V0 = [U0;dUdt0];
    
    tspan = [0 500];

    % run the integration
    [tlist,Vlist] = ode45(my_rate_func, tspan, V0);

    % extract displacement from Vlist
    % Vlist is [u1 u2 u3... u1* u2* u3*]
    Ulist = Vlist(:,1:num_masses)'; % make vertical
 

    %your code to generate an animation of the system
    % save as video if vidflag true
    if vidflag
        mypath1 = 'C:\Users\ssperou\mechemath06\';
        % C:\Users\sli2\OneDrive - Olin College of Engineering\MechE Math\mechemath06
        fname='mode1_animation.avi';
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