# hifi-6dof

A real-time six degree of freedom (6DOF) flight simulator in Julia. It flies NASA's F-16 model with the autopilot in a separate process over UDP, and is checked against NASA's check cases and a real rocket flight.

![Simulated and measured height of the Prometheus rocket, and the predicted spread of its peak height](docs/prometheus.png)

| Check | Result (Apple M4, 10 cores) |
|---|---|
| NASA's 18 atmospheric check cases | All inside the spread among NASA's own sims |
| Real rocket (Mach 0.95), peak height | 4,201 m simulated, 4,133 m on GPS: 1.7% high, nothing tuned |
| Autopilot over UDP, lockstep | 6,001 frames, bit for bit the same as in process |
| F-16 Monte Carlo | 485 one-minute flights per second on 10 threads |

## Run it

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
julia -t 4 --project=. scripts/checkcases.jl   # NASA comparison
julia --project=. scripts/prometheus.jl        # rocket against telemetry
julia --project=. scripts/sitl.jl              # autopilot in the loop
```

## Limits

- The autopilot is NASA's and has almost no delay margin: clean at 10 ms of sensor delay, oscillating at 20 ms.
- Rocket speed at burnout is 4% high, unexplained.
- Real time on macOS is best effort. Some runs miss frames.

Design, findings and the full list of open questions: [docs/notes.md](docs/notes.md).

## Sources

NASA Engineering and Safety Center [6DOF check cases](https://nescacademy.nasa.gov/flightsim/2015) and F-16 model (NASA/TM-2015-218675). Rocket flight data from the Western Engineering Rocketry Team through [RocketPy](https://github.com/RocketPy-Team/RocketPy) (MIT, license in `data/prometheus`).

Built with Claude Code.
