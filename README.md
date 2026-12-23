# hifi-6dof

A real-time six degree of freedom (6DOF) flight simulator in Julia. It flies NASA's F-16 model with the autopilot running as a separate flight computer process over UDP, runs Monte Carlo sets across threads, and is checked against NASA's published check cases and the telemetry of a real rocket flight.

![Simulated and measured height of the Prometheus rocket, and the predicted spread of its peak height](docs/prometheus.png)

## Results

Measured on an Apple M4 (10 cores), Julia 1.13.5. Every number comes from a script listed below.

| Check | Result |
|---|---|
| NASA's 18 atmospheric check cases (1 to 13.4, 15, 16) | All 18 fall inside the spread among NASA's own sims |
| Dropped sphere, 30 s | 2.6e-7 ft in altitude from the closest NASA sim |
| F-16 trimmed at Mach 0.5, 180 s, no autopilot | 0.001 ft in altitude from NASA sim 5, 0.15 ft from sim 4, 45 ft from sim 2 |
| Real rocket (Mach 0.95), peak height | 4,201 m simulated, 4,130 and 4,133 m on two GPS units: 1.7% high, nothing tuned |
| Flight computer over UDP, lockstep | 6,001 frames, bit for bit the same flight as the autopilot run in process |
| F-16 Monte Carlo | 485 one-minute flights per second on 10 threads, 6.0 times one thread |
| F-16 step cost | About 2 microseconds, no memory allocation |

## Run it

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl

julia -t 4 --project=. scripts/checkcases.jl               # NASA comparison table
julia --project=. scripts/prometheus.jl                    # rocket against telemetry
julia -t auto --project=. scripts/prometheus_montecarlo.jl
julia -t auto --project=. scripts/f16_montecarlo.jl
julia --project=. scripts/sitl.jl                          # flight computer in the loop
```

## How it works

- **Dynamics** (`src/dynamics.jl`): position and velocity in an Earth centered inertial frame, attitude as a quaternion, full inertia tensor, WGS-84 Earth with rotation and J2 gravity, US 1976 atmosphere, wind. Fixed step RK4, because a real-time loop needs the same work every frame.
- **DAVE-ML compiler** (`src/daveml.jl`): NASA publishes the F-16 as XML (AIAA S-119). A macro turns each file into straight-line Julia when the package compiles. It passes all the check data NASA ships inside the aero and engine files.
- **F-16** (`src/f16.jl`): NASA's aero, engine, mass and control law files, plus a Newton trim solver.
- **Rocket** (`src/rocket.jl`): thrust curve, burning propellant, Mach dependent drag, Barrowman normal force, launch rail.
- **Monte Carlo** (`src/montecarlo.jl`): each run has its own random stream, so results are the same for any number of threads and any run can be replayed alone.
- **Software in the loop** (`src/sitl.jl`): binary packets with a checksum, lockstep and real-time modes, injected delay, noise and packet loss, and a watchdog.

## What the validation showed

**The barometer was wrong, not just the sims.** The published RocketPy example for this flight reports a 7.3% error in peak height. It compares true height with a barometer that assumes a standard day, and the launch day was hot. Two GPS units put the peak about 240 m above the barometer. Against GPS, RocketPy is 1.4% high and this simulator 1.7% high.

**NASA's F-16 autopilot has almost no delay margin.** With 10 ms of added sensor delay it flies the 100 ft altitude step cleanly. At 20 ms the elevator swings 6 degrees back and forth without settling, and at 30 ms it hits its limits. The cause is the very high pitch rate gain in NASA's control law, which was written for perfect sensors. Sampling faster does not help.

**The rate frame matters near the pole.** NASA's files say "body rate" without naming a frame. Feeding the autopilot rates relative to the local north-east-down frame put the polar circle case 45 ft from the closest NASA sim. That frame spins without limit at the pole. Rates relative to the Earth brought it to 1.1 ft.

## Limits and open questions

- The choice of Earth-relative rates, for the aero model and the control law, is physically motivated, but it was found by comparing with NASA's sims. With the other choice cases 11 and 12 differ from sim 5 by 0.02 and 0.4 ft in altitude.
- NASA sims 4 and 5 fly the same setup. This simulator is further from both than they are from each other in three places: attitude in cases 13.3 and 13.4 and altitude in case 15. In 13.3 and 13.4, sim 5 appears to update its control law inside the integrator, which accounts for that gap.
- Sim 2 sits tens to hundreds of feet from every other F-16 result, this one included. Cause unknown.
- Case 12 is Mach 2 on NASA's subsonic aero model, because that is what NASA's case specifies. It checks the equations, not the aircraft.
- Rocket: speed at burnout is 4% high, unexplained. Early in the climb both GPS and barometer read well below the simulation, while the logged speed agrees with it. That points to sensor lag, which is an inference. Air temperature came from a sensor on the flight computer, and a standard day would put the peak at 4,077 m, 1.4% low.
- Rocket Monte Carlo: the spreads are assumptions. The measured peak falls at the 53rd percentile, or anywhere from the 36th to the 72nd depending on the air temperature used. Thrust misalignment is not included and would widen the spread.
- F-16 Monte Carlo: none of 10,000 flights lost control, but NASA's model has no engine lag, actuator lag or sensor error, so that is easier than real life.
- Real time on macOS is best effort. Runs at 500 and 1,000 Hz missed 0 of 10,001 and 3 of 20,001 frames. At 100 Hz, three of four runs missed none and one stalled for 0.3 s and missed 42 of 2,001.

## Sources

- Check cases and F-16 model: NASA Engineering and Safety Center, [6DOF check cases](https://nescacademy.nasa.gov/flightsim/2015), NASA/TM-2015-218675.
- Prometheus flight data: Western Engineering Rocketry Team, through [RocketPy](https://github.com/RocketPy-Team/RocketPy) (MIT license, copy in `data/prometheus`), which is also the source of the vehicle parameters.

Built with Claude Code.
