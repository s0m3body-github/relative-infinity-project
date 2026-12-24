# Reproduce the hydrogen comparison

Run from the project root. The stored physical columns are sufficient for the six ratio predictions, detector counts and experimental comparisons using standard-library Python. The input files record every target level, numerical control and spin column. The numerator and denominator use the same orbitals and thresholds. [Archive checksums and suite replay](replay.json) · [Data sources and calibrations](sources.md)

```sh
python3 -S -m unittest simulator.test_collision_response simulator.test_collision_light
python3 -S -m simulator check --case hydrogen-impact-ratio --json
python3 -S -m simulator check --case hydrogen-exchange-ratio --json
python3 -S -m simulator check --case hydrogen-target-ratio --json
python3 -S -m simulator check --case hydrogen-mixture-calibrated-ratio --json
python3 -S -m simulator check --case hydrogen-calibrated-excitation-angle --json
python3 -S -m simulator check --case hydrogen-elastic-flux --json
python3 -S -m simulator check --case hydrogen-target-elastic-flux --json
python3 -S -m simulator check --case hydrogen-mixture-excitation --json
mkdir -p build/hydrogen-response-replay
for product in targets controls beam gun hybrids mixture reductions overlap; do
  python3 -S -m quantum.electron_current.collision_light.response.reproduce "$product" "build/hydrogen-response-replay/$product.csv"
done
python3 -S -m quantum.electron_current.collision_light.response.correlation build/hydrogen-response-replay/correlation.csv
python3 -S -m quantum.electron_current.collision_light.response.redistribution build/hydrogen-response-replay build/hydrogen-response-replay/external-calibration.json
```

The angular support and two-impulse certificates use python-flint 0.9.0. The optional generator uses NumPy and SciPy. For larger targets the independent SuiteSparse implementation is available through CVXOPT, using the optional flag `--umfpack`. The archived solves used CVXOPT to resume sectors where the system SuperLU implementation terminated. Its two direct spin factorizations can be compared on the identical finite equations. For the larger runs, checkpointing writes each completed incident-energy and angular-momentum sector separately. The physical inputs determine the checkpoint directory. The direct option eliminates the exterior coordinates and factors the inner equations, which avoids slowly converging restarted iterations for the lowest partial waves. The generator checks outgoing flux for both spins. [Scattering equations](../scattering.py) · [Independent factorizations](test_direct.py)

```sh
python3 -m unittest quantum.electron_current.collision_light.response.test_enclosure quantum.electron_current.collision_light.response.test_angular_return
python3 -m unittest quantum.electron_current.collision_light.test_solver quantum.electron_current.collision_light.response.test_direct
python3 -m quantum.electron_current.collision_light.response.enclosure quantum/electron_current/collision_light/response/data/sidebands.json build/hydrogen-response-replay/support.csv
python3 -m quantum.electron_current.collision_light.response.enclosure quantum/electron_current/collision_light/response/data/sidebands.json build/hydrogen-response-replay/support2.csv --half-width 2 --steps 200
python3 -m quantum.electron_current.collision_light.response.enclosure quantum/electron_current/collision_light/response/data/gun-lines.json build/hydrogen-response-replay/gun-support.csv --half-width 2 --steps 200
for n in 34 36; do
  python3 -m quantum.electron_current.collision_light.response.enclosure "quantum/electron_current/collision_light/response/data/target$n.json" "build/hydrogen-response-replay/target$n-support.csv" --nominal-only --half-width 2 --steps 200
done
python3 -m quantum.electron_current.collision_light.response.angular_return build/hydrogen-response-replay/return.csv
python3 -m quantum.electron_current.collision_light.response.projection build/hydrogen-response-replay/projection.csv
python3 -m quantum.electron_current.collision_light.response.figure build/hydrogen-response-replay/hydrogen_counts.png
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m quantum.electron_current.collision_light.generate --counts 8,7,5,4 --radius 120 --order 10 --lmax 112 --exchange-through 32 --energies 99,101,199,201 --workers 4 --out build/hydrogen-response-replay/sidebands.json
python3 -m quantum.electron_current.collision_light.generate --counts 8,7,5,4 --radius 120 --order 10 --lmax 112 --exchange-through 32 --energies 99.7,100.3,199.7,200.3 --workers 4 --umfpack --direct-through 2 --out build/hydrogen-response-replay/gun-lines.json
python3 -m quantum.electron_current.collision_light.generate --counts 10,9,8,7 --radius 120 --order 10 --lmax 112 --exchange-through 32 --energies 54,54.4,100,200 --workers 3 --worker-batch 15 --umfpack --direct-through 3 --checkpoint build/hydrogen-response-replay/checkpoints --out build/hydrogen-response-replay/target34.json
python3 -m quantum.electron_current.collision_light.generate --counts 13,12,11 --radius 120 --order 10 --lmax 112 --exchange-through 32 --energies 54,54.4,100,200 --workers 3 --worker-batch 15 --umfpack --direct-through 3 --checkpoint build/hydrogen-response-replay/checkpoints --out build/hydrogen-response-replay/target36.json
```

To resume one partial wave per process, run the five named groups below. Each completed sector passes the flux check before being saved atomically. The archive merger checks the target and numerical controls across energies. Twelve separately recomputed sectors of the larger high-energy targets reproduce every detected complex column and first Born coefficient to within $7.8\times10^{-11}$. The normalization check applies inside each retained target space. [Repeated sectors](verification.csv) · [Earlier 18-orbital controls and generation](../reproduction.md#reproduce-the-basis-comparison-and-plot)

```sh
for group in 34 36 34-low 36-low gun; do
  python3 -m quantum.electron_current.collision_light.response.isolated "$group" build/hydrogen-response-replay --workers 3 --backend superlu
done
python3 -m quantum.electron_current.collision_light.response.verify_columns build/hydrogen-response-replay build/hydrogen-response-replay/verification.csv
for n in 34 36; do
  python3 -S -m quantum.electron_current.collision_light.response.reproduce merge "build/hydrogen-response-replay/merged$n.json" "build/hydrogen-response-replay/target$n.json" "build/hydrogen-response-replay/target$n-low.json"
done
```

The original target registry, eighteen-orbital sensitivity, 24-orbital amplitudes, both photon polarimeters and all three lifetimes stay available in the parent study. Reporting results by target shows how each change transfers to the other measurements. The complete suite and both parity preparations retain the older argon, helium, krypton and hydrogen beam controls. A measurement command returns status 1 when a scored discrepancy remains.

```sh
python3 -m unittest discover -s simulator -t . > build/hydrogen-response-replay/unit.log 2>&1
for prep in ideal stage-survival; do
  python3 -S -m simulator check --preparation "$prep" --json > "build/hydrogen-response-replay/check-$prep.json"
  python3 -S -m simulator parity --preparation "$prep" --json > "build/hydrogen-response-replay/parity-$prep.json"
done
python3 -S -m quantum.electron_current.collision_light.response.replay build/hydrogen-response-replay build/hydrogen-response-replay/replay.json
```
