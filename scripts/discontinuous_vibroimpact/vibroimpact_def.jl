using DiffEqCallbacks: PresetTimeCallback, VectorContinuousCallback
using OrdinaryDiffEqVerner


function sys_event(gstop, x, t, int)
    p0 = int.p

    Vm = x[1]
    Xr = x[2]
    Vr = x[3]
    s  = x[4]

    T = p0[1]; D = p0[2]; alpha = p0[3]; gamma = p0[4]; G1 = p0[5];
    G2 = p0[6]; G3 = p0[7]; ka2 = p0[8]; ka3 = p0[9]; xi = p0[10];
    Hk2 = p0[11]; Hk3 = p0[12]; Hvel = p0[13]; Fe = p0[14];

    f0  = (Xr+G1)+2*xi*Vr
    f2  = ka2*(Xr-G2)
    f3  = ka3*(Xr+G3)
    Fmc = alpha*Fe-f0-Hk2*f2-Hk3*f3
    Vc  = Vm-Vr

    if Hvel == 0
        gstop[1] = 1
        gstop[2] = Xr-G2
        # gstop[3] = -(Xr-G2)
        gstop[4] = Xr+G3
        # gstop[5] = -(Xr+G3)
        gstop[6] = Fmc-1
        gstop[7] = -(Fmc+1)
        gstop[8] = s-D*T
        gstop[9] = s-T
    elseif Hvel == 1
        gstop[1] = -Vc
        gstop[2] = Xr-G2
        # gstop[3] = -(Xr-G2)
        gstop[4] = Xr+G3
        # gstop[5] = -(Xr+G3)
        gstop[6] = 1
        gstop[7] = 1
        gstop[8] = s-D*T
        gstop[9] = s-T
    else
        gstop[1] = Vc
        gstop[2] = Xr-G2
        # gstop[3] = -(Xr-G2)
        gstop[4] = Xr+G3
        # gstop[5] = -(Xr+G3)
        gstop[6] = 1
        gstop[7] = 1
        gstop[8] = s-D*T
        gstop[9] = s-T
    end
end

function sys_reset!(int, idx)
    x  = int.u
    p0 = int.p

    Vm = x[1]
    Xr = x[2]
    Vr = x[3]
    s  = x[4]

    T = p0[1]; D = p0[2]; alpha = p0[3]; gamma = p0[4]; G1 = p0[5];
    G2 = p0[6]; G3 = p0[7]; ka2 = p0[8]; ka3 = p0[9]; xi = p0[10];
    Hk2 = p0[11]; Hk3 = p0[12]; Hvel = p0[13]; Fe = p0[14];

    f0  = (Xr+G1)+2*xi*Vr
    f2  = ka2*(Xr-G2)
    f3  = ka3*(Xr+G3)
    Fmc = alpha*Fe-f0-Hk2*f2-Hk3*f3

    if idx == 1
        if abs(Fmc) <= 1
            Hvel = 0
        elseif Fmc < -1
            Hvel = 1
        else
            Hvel = -1
        end
    elseif idx == 2
        Hk2 = 1
    elseif idx == 3
        Hk2 = 0
    elseif idx == 4
        Hk3 = 0
    elseif idx == 5
        Hk3 = 1
    elseif idx == 6
        Hvel = -1
    elseif idx == 7
        Hvel = 1
    elseif idx == 8
        Fe = 0
    elseif idx == 9
        Fe = 1
        int.u[4] = 0
    end
    int.p[11:14] = [Hk2, Hk3, Hvel, Fe]
end

# This is the updated function form that will overwrite the previous one
function sys_reset!(int, simultaneous_events)
    x  = int.u
    p0 = int.p

    Vm = x[1]
    Xr = x[2]
    Vr = x[3]
    s  = x[4]

    T = p0[1]; D = p0[2]; alpha = p0[3]; gamma = p0[4]; G1 = p0[5];
    G2 = p0[6]; G3 = p0[7]; ka2 = p0[8]; ka3 = p0[9]; xi = p0[10];
    Hk2 = p0[11]; Hk3 = p0[12]; Hvel = p0[13]; Fe = p0[14];

    f0  = (Xr+G1)+2*xi*Vr
    f2  = ka2*(Xr-G2)
    f3  = ka3*(Xr+G3)
    Fmc = alpha*Fe-f0-Hk2*f2-Hk3*f3

    if simultaneous_events[1] == 1
        if abs(Fmc) <= 1
            Hvel = 0
        elseif Fmc < -1
            Hvel = 1
        else
            Hvel = -1
        end
    elseif simultaneous_events[2] == 1
        Hk2 = 1
    elseif simultaneous_events[2] == -1
        Hk2 = 0
    elseif simultaneous_events[4] == 1
        Hk3 = 0
    elseif simultaneous_events[4] == -1
        Hk3 = 1
    elseif simultaneous_events[6] == 1
        Hvel = -1
    elseif simultaneous_events[7] == 1
        Hvel = 1
    elseif simultaneous_events[8] == 1
        Fe = 0
    elseif simultaneous_events[9] == 1
        Fe = 1
        int.u[4] = 0
    end
    int.p[11:14] = [Hk2, Hk3, Hvel, Fe]
end

function sys_resetT0!(ds::DynamicalSystem)
    p = current_parameters(ds)
    x = current_state(ds)
    sys_resetT0!(x, p)
end

function sys_resetT0!(int)
    x = int.u; p = int.p
    sys_resetT0!(x, p)
end

function sys_resetT0!(x, p0)
    Vm = x[1]
    Xr = x[2]
    Vr = x[3]
    s  = x[4]

    T = p0[1]; D = p0[2]; alpha = p0[3]; gamma = p0[4]; G1 = p0[5];
    G2 = p0[6]; G3 = p0[7]; ka2 = p0[8]; ka3 = p0[9]; xi = p0[10];
    Hk2 = p0[11]; Hk3 = p0[12]; Hvel = p0[13]; Fe = p0[14];

    f0 = (Xr+G1)+2*xi*Vr
    f2 = ka2*(Xr-G2)
    f3 = ka3*(Xr+G3)
    Vc  = Vm-Vr

    if Xr-G2 >= 0
        Hk2 = 1
    else
        Hk2 = 0
    end

    if Xr+G3 <= 0
        Hk3 = 1
    else
        Hk3 = 0
    end

    if s < D*T
        Fe = 1
    else
        Fe = 0
    end

    Fmc = alpha*Fe-f0-Hk2*f2-Hk3*f3

    if abs(Vc) <= 1e-10
        if abs(Fmc) <= 1
            Hvel = 0
        elseif Fmc < -1
            Hvel = 1
        else
            Hvel = -1
        end
    elseif Vc > 0
        Hvel = 1
    else
        Hvel = -1
    end
    p0[11:14] = [Hk2, Hk3, Hvel, Fe]
end

function sys_VF1!(dx, x, p0, t)
    Vm = x[1]
    Xr = x[2]
    Vr = x[3]
    s  = x[4]

    T = p0[1]; D = p0[2]; alpha = p0[3]; gamma = p0[4]; G1 = p0[5];
    G2 = p0[6]; G3 = p0[7]; ka2 = p0[8]; ka3 = p0[9]; xi = p0[10];
    Hk2 = p0[11]; Hk3 = p0[12]; Hvel = p0[13]; Fe = p0[14];

    f0 = (Xr+G1)+2*xi*Vr
    f2 = ka2*(Xr-G2)
    f3 = ka3*(Xr+G3)

    dx[1] = alpha*Fe-f0-Hk2*f2-Hk3*f3
    dx[2] = Vr
    dx[3] = alpha*Fe-f0-Hk2*f2-Hk3*f3+abs(Hvel)*(alpha*Fe-f0-Hk2*f2-Hk3*f3+Hvel)/gamma
    dx[4] = 1.0
    return nothing # I added that
end

function vibroimpact()
    p0 = [
        3.70378185102741,  # "T"
        0.5,  # "D"
        0.577645538896947,  # "alpha"
        5.42236842105263,  # "gamma"
        0,  # "G1"
        0.456061690536498,  # "G2"
        0,  # "G3"
        408.75,  # "ka2"
        306.75,  # "ka3"
        0.339855329128207,  # "xi"
        0.0,  # "Hk2"
        0.0,  # "Hk3"
        0.0,  # "Hvel"
        0.0,  # "Fe"
    ]
    cb0 = PresetTimeCallback(0, sys_resetT0!; save_positions = (false, false),)
    cb  = VectorContinuousCallback(sys_event, sys_reset!, 9; save_positions = (false, false))
    cbT = CallbackSet(cb0, cb)

    prob = ODEProblem(sys_VF1!, zeros(4), (0.0, p0[1]*100), p0)

    diffeq = (alg = Vern9(),
        reltol   = 1e-7,
        abstol   = 1e-10,
        callback = cbT
    )

    ds = CoupledODEs(prob, diffeq)
    return ds
end

function transform_to_units(x, v, t)
    return x*7.45991837541, v*382.685738074646, t*19.4935886896179
end