function ComputeTime
%function updateTime

    global dt;
    global duration;
    global outputdt;
    global L;
    global outputL;

    L = getL(duration,dt);
    outputL = getL(outputdt, dt);

