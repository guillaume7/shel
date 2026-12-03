function ComputeModelInput
%function ComputeModelInputs

    global time;
    global timetr;
    global dt;
    global frame;

    %GR : clears figure of images
    frame = 1;
    time = 0.;
    timetr = time + 2 * dt;
    ComputeTime;
    makecoordinates;
    fillfields;

