# Launch, field and imaging evidence

23 December 2026 · [Findings](flight.md) · [Earlier receipts](runs.md) · [Scheduler](../../../../../../../../ansible/README.md#queue-a-whole-study) · [Dashboard](https://scheduler.invalid/#studies)

The controller first checked the previous Stanford collection through `289bb62bfd274d73b45024b366debcb5`. The two independent campaigns use different apparatus timings. All numerical work, checks and reductions use the shared queue on Brain, D1 and D2. The registered replay uses the existing general regression graph. Each graph includes a final reduction.

| Study | Jobs | Private revision | Study ID | Final job |
|---|---:|---|---|---|
| world-launch | 43 | `fa11f180fcfdf84a0cfeea4f36f7f1911f8dd474` | [`3d47f1f70c6a490a8de38ff1cde3de3a`](https://scheduler.invalid/?study=3d47f1f70c6a490a8de38ff1cde3de3a#studies) | `baa212a5fae243dc9089fa994042b5a5` |
| world-packet | 452 | `109993b168c7edf66c4f9d2ece01ba3a04e92123` | [`26b3f351b1474f578cdf91bae68f3834`](https://scheduler.invalid/?study=26b3f351b1474f578cdf91bae68f3834#studies) | `42bc8b9ed14f433ba65c6e9418d182b4` |
| world-bias | 146 | `fb9da237a8f4d39eb2bd5474b698fd662faf26e9` | [`220e01f15679438f864667df9ae14a57`](https://scheduler.invalid/?study=220e01f15679438f864667df9ae14a57#studies) | `4fb4cac712d94c158f97419678afc789` |
| world-tolerance | 219 | `e72e6aad658fe87c3f6d6853cbb6fd08c9c862fe` | [`30d8f88927d2466fb0cdd8bcbfcbcff9`](https://scheduler.invalid/?study=30d8f88927d2466fb0cdd8bcbfcbcff9#studies) | `a3c69bfe26a24207a70821269b542ec7` |
| world-probe-field | 74 | `f0d4852d90f90ff36498f0d999dfe759d38927dd` | [`f4a6f6a44f924424a9537c1a3c202be2`](https://scheduler.invalid/?study=f4a6f6a44f924424a9537c1a3c202be2#studies) | `a00e9fc00a584e609e79d190544a0d38` |
| world-field-check | 38 | `b78d24ce16630dc1a725238723ee72338012df73` | [`ca94b1b3e3d04b17902a0e0cac898826`](https://scheduler.invalid/?study=ca94b1b3e3d04b17902a0e0cac898826#studies) | `0d4bd52cca3f427d89a3775ee69ecf24` |
| world-field-ball | 30 | `75bdeec627bb60366157d44c33215d795c985b10` | [`4e9e2d186d944b15a6976b6d12a2052a`](https://scheduler.invalid/?study=4e9e2d186d944b15a6976b6d12a2052a#studies) | `6e09903ed348456c8992122347ffd16a` |
| j0651-debug-regression | 6 | `75bdeec627bb60366157d44c33215d795c985b10` | [`7ff49554ec544609a81044b9b92b6c66`](https://scheduler.invalid/?study=7ff49554ec544609a81044b9b92b6c66#studies) | `4cfffdf468324c8181b89468bc986137` |
| world-flight-field | 434 | `31588c735fd7a08a73cdf11a7c24f9e83d63b972` | [`1dd9da0a807d49deb3ca3a86207b109b`](https://scheduler.invalid/?study=1dd9da0a807d49deb3ca3a86207b109b#studies) | `9e25bc0c6f604029a6a47bc9dc0dcb82` |
| world-short-kicks | 379 | `8580e8dbc8bd7987421df7125f7b025e0cefba43` | [`b33007053f9a47a4b491b232ddcae331`](https://scheduler.invalid/?study=b33007053f9a47a4b491b232ddcae331#studies) | `58b1f750865445309050aba35ace9d98` |

## Collect

Run these commands from the project root. Use the script again after outstanding jobs finish. The controller checks packet integrity and stores reports under `build/`.

```bash
python3 -S -m rip_queue.client studies
out=build/one-rule/flight
mkdir -p "$out"
while read -r name study revision last; do
    python3 -S -m rip_queue.client studies "$study" --json > "$out/$name.json" || continue
    jq '{study,revision,counts,waiting}' "$out/$name.json"
    if jq -e --arg rev "$revision" --arg id "$last" '.revision==$rev and (.stages[-1].jobs[0] | .id==$id and .status=="completed")' "$out/$name.json" >/dev/null; then
        python3 -S -m rip_queue.client fetch "$last" || continue
        jq -e '.files["summary.json"].data' "build/brain-compute/results/$last.json" > "$out/$name-summary.json"
    fi
done <<'STUDIES'
world-launch 3d47f1f70c6a490a8de38ff1cde3de3a fa11f180fcfdf84a0cfeea4f36f7f1911f8dd474 baa212a5fae243dc9089fa994042b5a5
world-packet 26b3f351b1474f578cdf91bae68f3834 109993b168c7edf66c4f9d2ece01ba3a04e92123 42bc8b9ed14f433ba65c6e9418d182b4
world-bias 220e01f15679438f864667df9ae14a57 fb9da237a8f4d39eb2bd5474b698fd662faf26e9 4fb4cac712d94c158f97419678afc789
world-tolerance 30d8f88927d2466fb0cdd8bcbfcbcff9 e72e6aad658fe87c3f6d6853cbb6fd08c9c862fe a3c69bfe26a24207a70821269b542ec7
world-probe-field f4a6f6a44f924424a9537c1a3c202be2 f0d4852d90f90ff36498f0d999dfe759d38927dd a00e9fc00a584e609e79d190544a0d38
world-field-check ca94b1b3e3d04b17902a0e0cac898826 b78d24ce16630dc1a725238723ee72338012df73 0d4bd52cca3f427d89a3775ee69ecf24
world-field-ball 4e9e2d186d944b15a6976b6d12a2052a 75bdeec627bb60366157d44c33215d795c985b10 6e09903ed348456c8992122347ffd16a
j0651-debug-regression 7ff49554ec544609a81044b9b92b6c66 75bdeec627bb60366157d44c33215d795c985b10 4cfffdf468324c8181b89468bc986137
world-flight-field 1dd9da0a807d49deb3ca3a86207b109b 31588c735fd7a08a73cdf11a7c24f9e83d63b972 9e25bc0c6f604029a6a47bc9dc0dcb82
world-short-kicks b33007053f9a47a4b491b232ddcae331 8580e8dbc8bd7987421df7125f7b025e0cefba43 58b1f750865445309050aba35ace9d98
STUDIES
```

For an idempotent submission at a listed revision the command is `python3 -S -m rip_queue.client start "$name" --revision "$revision"`. The scheduler retains the original study key. Inspect the graph before requesting fresh work.

## Camera fixture and loss inversion

The [original reduction](packet_results.json) retains its gap. The only flag is the six-test job `fc78b99bb86c4933a3165e2d8d481283` whose synthetic final amplitude was real and could not be multiplied in place by a complex phase. Each physical branch already carries complex amplitudes. Recheck `0d41192a77ce45e1a156ae65c273e91f` at `caba0272de257957856f5a92baed4be217bfeef4` fixed the fixture and exposed inadequate support for the new synthetic equal-arm image. Its half window did not cover 13 mm. Job `2676ae2dfece445ca7a01ef72c3c1636` at `0aa990beca37261aba2462b2150ee09ea83846dd` used 32,768 grid points in that synthetic check and passed all seven tests.

The [independent reduction](packet_check_results.json) is `452d022167a54279a308ab91179355f7` at `79b91695fff21de6ef37c8b2311ef88aeaeed9a9`. It rechecked every original input hash, the unchanged propagation code, all seven tests and the extrema against the original summary. No physical trajectories were rerun. The independent camera anchors and all exposures remain in the original job graph.

```bash
python3 -S -m rip_queue.client fetch fc78b99bb86c4933a3165e2d8d481283
python3 -S -m rip_queue.client fetch 0d41192a77ce45e1a156ae65c273e91f
python3 -S -m rip_queue.client fetch 2676ae2dfece445ca7a01ef72c3c1636
python3 -S -m rip_queue.client fetch 452d022167a54279a308ab91179355f7
```

<details>
<summary>Original Bash submission for the camera audit, using the reports above</summary>

```bash
set -eo pipefail
out=build/one-rule/flight
mapfile -t ids < <(jq -r '.stages[0].jobs[].id' "$out/world-packet.json")
args=()
for job in "${ids[@]}"; do args+=(--after "$job"); done
rev=79b91695fff21de6ef37c8b2311ef88aeaeed9a9
python3 -S -m rip_queue.client submit world-packet-check --revision "$rev" --key "whole-packet-$rev" "${args[@]}" |tee "$out/packet-audit-start.json"|jq -c '[.id,.status]'
```

</details>

## Sensor verification and shorter periods

All 379 jobs of `world-short-kicks` completed. The [collected summary](short_kicks_results.json) contains 378 input hashes and no refinement flags. The [GR/SR review](../../../../../status.md#reproduction) includes the pulse overlap sensitivity. The [interpretation](flight.md#what-changes-below-300-µs) keeps the hypothetical field limits separate from the published measurement.

The [combined study](cobias_results.json) retains the original 432 warnings. The [refinement](finefield.md) reuses the 433 original packets in `world-refine-sensors`, job `ac157124c9b94aae964cef315960c0ac` at `8580e8dbc8bd7987421df7125f7b025e0cefba43`. The companion study `world-short-kicks` includes the shorter positive kick intervals, two resolutions and a dependent comparison.

```bash
python3 -S -m rip_queue.client status ac157124c9b94aae964cef315960c0ac
python3 -S -m rip_queue.client fetch ac157124c9b94aae964cef315960c0ac
python3 -S -m rip_queue.client studies b33007053f9a47a4b491b232ddcae331
python3 -S -m rip_queue.client fetch 58b1f750865445309050aba35ace9d98
```

<details>
<summary>Original Bash submission for the shared sensor check</summary>

```bash
set -eo pipefail
out=build/one-rule/flight
mapfile -t ids < <(jq -r '.stages[0].jobs[].id' "$out/world-flight-field.json")
args=()
for job in "${ids[@]}"; do args+=(--after "$job"); done
rev=8580e8dbc8bd7987421df7125f7b025e0cefba43
python3 -S -m rip_queue.client submit world-refine-sensors --revision "$rev" --key "sensor-check-$rev" "${args[@]}" |tee "$out/sensor-check-start.json"|jq -c '[.id,.status]'
```

</details>

## Field refinements

The [first single-probe audit](probe_results.json) retained three flags for more than 1 µrad change between quadratures. The [finer audit](guardfield_results.json) tested all 910 locations again, with all changes within tolerance on the nominal geometry. The [unit-ball test](jointfield_results.json) used both finer meshes for the 14 inconclusive positions. Keep the two alternate launch geometries in the flagged calculation separate. The combined flight study uses independent checks on its own two meshes.
