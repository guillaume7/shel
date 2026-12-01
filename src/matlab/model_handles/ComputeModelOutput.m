function ComputeModelOutput( handles )
%function ComputeModelOutputs( handles ) [old ComputeModel]

%Time parameters and output parameters
global L;
global outputL;
%global dt;
global time;
%global timetr;
global frame;
global printG;
global film;
global mov;
global myfullfile;
global mydir;
global optprint;

%tracer parameters
global tracer;
%global Tr;
%global K;

s = GUI_common_handles;

%Movie initialization
clear mex;
tic;
ol = 0;
movie = false;

%Define the type of output
switch optprint
    case {11, 12, 13, 14, 15}
        movie = true;
end

% Write output of initial condition to disk.
if printG    
    if movie
        %Open a new avi file.
        filename = sprintf('%s.avi', [mydir,'/',myfullfile]);
        mov = avifile(filename,'fps', 10,'quality',100,'compression','None');
    end
    s.GUI_printit(frame, handles, optprint);
    frame = frame + 1;
end 

% Main loop in time
ltr = 0;
for l = 1 : L           
    
    %Takes care of the numerical scheme
    %for momentum and for the tracer
    %This line can easily be replaced
    %with a switch, choosing one kernel
    %among many (mex file kernel, other
    %kernels ...).
    kernel_SHEL(l);
    
% Take care of plotting the outputs and write them to disk.
    if ol == outputL
        
        ol=0;
               
        if film
            s.GUI_plotmodel(handles);
            pause(0.1); %s
        end
        if printG
            s.GUI_printit(frame, handles, optprint);
            frame = frame + 1;
        end

        %Display time
        strin = sprintf('time = %0.3g s', time);
        set(handles.timetext,'String',strin);
        pause(0.01); %s pause (required if I want to update the clock).
        
    end
    ol=ol+1;
    
%End of main loop in time    
end

% Take care of writing the final output on disk
if printG
if movie
    mov = close(mov);
end
end

if ~film
    s.GUI_plotmodel(handles);
end

% Display simulation statistics and performance
cput = toc;
disp(sprintf('Elapsed time: %0.5f s\nTime per iteration: %0.5f s\n', cput, cput/L));
if tracer
    disp(sprintf('Made %0.3d tracer iterations on a total of %0.3d iterations', ltr, l));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Here starts the Kernel part
%%the numerical scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

