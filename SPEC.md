# hifi-6dof

A real-time six degree of freedom flight simulator in Julia. It flies NASA's F-16 model with a flight computer in the loop, runs large Monte Carlo sets, and is checked against NASA's published check cases and against telemetry from a real rocket flight.

## In
1. Physics core: ECI rigid body dynamics, WGS-84, J2, US 1976 atmosphere, wind, fixed step RK4. (`src/environment.jl`, `src/dynamics.jl`, `src/simulate.jl`, done)
2. DAVE-ML compiler: turns NASA's S-119 XML models into fast Julia functions. (`src/daveml.jl`)
3. F-16: aero, engine, mass and autopilot from NASA's files, plus a trim solver. (`src/f16.jl`)
4. NASA check cases 1 to 13.4, 15 and 16, compared with NASA's own sims. (`src/checkcases.jl`)
5. Prometheus rocket: the 2022 flight compared with its telemetry. (`src/rocket.jl`)
6. Monte Carlo: multithreaded, reproducible for any thread count. (`src/montecarlo.jl`)
7. SITL: the autopilot in a separate process, talking to the sim over UDP, in lockstep and in real time. (`src/sitl.jl`, `scripts/flight_computer.jl`)

## Out
Live graphics, orbital cases, case 14 (NASA publishes none), case 17, hardware in the loop, actuator models that NASA's data does not include.

## Done means
- `julia --project=. test/runtests.jl` passes.
- Every number in the README comes from a script in `scripts/` that anyone can rerun.
- Errors are reported as they are. No tuning of physics to match a reference, and any gap is explained or listed as open.
