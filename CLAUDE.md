# hifi-6dof

- Test: `julia --project=. test/runtests.jl`. One file: `julia --project=. test/test_<name>.jl`. Use `-t auto` for Monte Carlo.
- SI and radians inside. Convert only at the edges with the constants in `src/units.jl`. NASA's data and DAVE-ML models are in US units and degrees.
- The step must not allocate. Tests check this.
- Never tune a model constant to match reference data. If something does not match, find the cause or write it down as open.
- NASA's F-16 aero data is subsonic. Case 12 (Mach 2) uses it anyway, because NASA's check case does.
- Reference sims disagree with each other in places. Sim 4 agrees with this code most closely in cases 1 and 2.
- No em dashes. Plain, short prose in docs and comments.
