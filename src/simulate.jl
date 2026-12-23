# Fixed step RK4. Fixed because a real-time loop needs the same work every frame.
export step_rk4, simulate, Trajectory

@inline function step_rk4(veh::Vehicle, env::Environment, x::State, u, t, dt)
    k1 = dynamics(veh, env, x, u, t)
    k2 = dynamics(veh, env, x + dt / 2 * k1, u, t + dt / 2)
    k3 = dynamics(veh, env, x + dt / 2 * k2, u, t + dt / 2)
    k4 = dynamics(veh, env, x + dt * k3, u, t + dt)
    y = x + dt / 6 * (k1 + 2k2 + 2k3 + k4)
    q = qnormalize(SVector(y[7], y[8], y[9], y[10]))
    State(y[1], y[2], y[3], y[4], y[5], y[6], q[1], q[2], q[3], q[4], y[11], y[12], y[13])
end

struct Trajectory{U}
    t::Vector{Float64}
    x::Vector{State}
    u::Vector{U}
    fc::Vector{FlightCondition}
end

"""
    simulate(veh, env, x0; dt, tf, controller, save_every = 1, stop = never)

Run from t = 0 to tf. `controller(t, x, fc)` runs once per step and its output is held for the step.
`stop(t, x, fc)` ends the run early. Every `save_every` steps is stored.
"""
function simulate(veh::Vehicle, env::Environment, x0::State; dt = 0.01, tf = 30.0,
                  controller::C = (t, x, fc) -> nothing, save_every = 1, stop::S = (t, x, fc) -> false) where {C,S}
    n = round(Int, tf / dt)
    x = x0
    fc = flight_condition(env, x, 0.0)
    u = controller(0.0, x, fc)
    tr = Trajectory([0.0], [x], [u], [fc])
    for k in 1:n
        x = step_rk4(veh, env, x, u, (k - 1) * dt, dt)
        t = k * dt
        fc = flight_condition(env, x, t)
        u = controller(t, x, fc)
        done = stop(t, x, fc)
        if k % save_every == 0 || done
            push!(tr.t, t); push!(tr.x, x); push!(tr.u, u); push!(tr.fc, fc)
        end
        done && break
    end
    tr
end
