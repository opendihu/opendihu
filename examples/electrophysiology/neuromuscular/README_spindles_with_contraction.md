# Muscle spindles with contraction

These examples are derived from `neurons_with_contraction`. They keep only the muscle spindles and drop the Golgi tendon organs and interneurons.

| Example | Geometry | Electrophysiology | Status |
|---|---|---|---|
| `spindles_with_contraction` | biceps | prescribed activation | runs (5 s simulated, ~2 h) |
| `spindles_with_contraction_electrophysiology` | biceps | `FastMonodomainSolver` | runs (5 s simulated, very slow) |
| `cuboid_spindles_with_contraction_electrophysiology` | cuboid (`muscle6/`) | `FastMonodomainSolver` | crashes at t = 20 ms, see below |
| `cuboid_spindles_with_contraction_electrophysiology_no_callback` | cuboid (`muscle6/`) | `FastMonodomainSolver` | crashes at t = 20 ms, see below |
| `cuboid_spindles_with_motoneurons` | cuboid (`muscle6/`) | `FastMonodomainSolver` | runs (50 ms simulated, ~2 min) |

## Running

All examples are built and run the same way:

```
cd <example>
scons BUILD_TYPE=release
cd build_release
./neurons_with_contraction ../settings_neurons_with_contraction.py spindles.py
```

## Known issue: crash at t = 20 ms

The two `cuboid_spindles_with_contraction_electrophysiology*` cases stop at t = 20 ms with `Floating point exception` in `FastMonodomainSolverBase::isCurrentPointStimulated`. `../input/MU_firing_times_always.txt` ends with an empty line, which is read as an empty row of firing events. The modulo over that row's size divides by zero.

`cuboid_spindles_with_motoneurons` uses `setSpecificStatesCallFrequency = 0.01`, so its first stimulation check (t = 100 ms) is after its end time and it never reaches this code.
