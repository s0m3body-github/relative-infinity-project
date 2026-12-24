"""One Linux host sample for job admission and the live resource dashboard."""

from collections import Counter
import json
import math
import os
from pathlib import Path
import shutil
import time

GIB = 1024**3
MEMORY_LIMIT = {"compact": GIB // 2, "light": 2 * GIB, "medium": 4 * GIB, "heavy": 12 * GIB, "large": 40 * GIB}
WARMUP = 120
HOST_RESERVE = 16 * GIB
DISK_FLOOR = 100 * GIB
CGROUP = Path("/sys/fs/cgroup")
TICKS = os.sysconf("SC_CLK_TCK")
PAGE = os.sysconf("SC_PAGE_SIZE")


def launch_record(state, row):
    slot = state / "active" / row["id"]
    for folder in (slot, state / "active"):
        try:
            record = json.loads((folder / "launch.json").read_bytes())
        except FileNotFoundError:
            continue
        if record.get("token") == row["token"]:
            return folder, record
    return slot, {}


def memory_class(row):
    plan = row["plan"]
    # Previously queued versions used the light class for these bounded detector tables.
    if plan.get("memory_class") == "light" and plan.get("recipe") in (
        "hydrogen-encounter-fractions", "hydrogen-encounter-spectrum"
    ):
        return "compact"
    if plan.get("recipe") == "hydrogen-forecast-outer" and plan.get("memory_class") == "heavy":
        return "medium"
    if (
        plan.get("recipe") == "hydrogen-eighth-transfer"
        and plan.get("memory_class") == "heavy"
        and plan["parameters"]["energy"] in ("50", "54.4")
    ):
        # Archived validation reads used at most 389 MiB on either atom.
        return "light"
    if plan.get("recipe") == "hex-incident":
        # The two-electron block count grows quadratically with angular momentum.
        # These crossovers reserve a larger unit before the measured 12 GiB limit.
        large_from = {"base": 21, "angular": 13, "radial": 11, "joint": 10}
        params = plan["parameters"]
        if params["j"] >= large_from[params["grid"]]:
            return "large"
    return plan.get("memory_class", "heavy")


def step_started(state, row):
    if not row["token"]:
        return None
    try:
        return (
            (state / "runs" / row["id"] / "receipts" / (row["token"] + ".started"))
            .stat(follow_symlinks=False)
            .st_mtime
        )
    except FileNotFoundError:
        return None


def unit_name(row, legacy=False, launched=None):
    if legacy:
        return "rip-experiment.service"
    selected = memory_class(row) if launched is None else launched.get(
        "memory_class", row["plan"].get("memory_class", "heavy")
    )
    return f"rip-{selected}@{row['id']}.service"


class Rates:
    """CPU percentages use two samples of cumulative CPU seconds on the same clock."""

    def __init__(self):
        self.now = None
        self.current = {}
        self.memory = {}

    def start(self, now):
        self.elapsed = now - self.now if self.now is not None else 0
        self.now = now
        self.previous, self.current = self.current, {}
        self.prior_memory, self.memory = self.memory, {}

    def percent(self, key, seconds):
        self.current[key] = seconds
        old = self.previous.get(key)
        if old is None or seconds < old or self.elapsed <= 0:
            return None
        return 100 * (seconds - old) / self.elapsed

    def growth(self, key, size):
        old, slope = self.prior_memory.get(key, (size, 0))
        if self.elapsed > 0:
            weight = -math.expm1(-self.elapsed / 15)
            slope += weight * ((size - old) / self.elapsed - slope)
        self.memory[key] = (size, slope)
        return max(0, slope)


def numbers(path):
    return dict(line.split() for line in path.read_text().splitlines())


def process(pid, rates):
    raw = Path(f"/proc/{pid}/stat").read_text(errors="replace")
    end = raw.rindex(")")
    name = raw[raw.index("(") + 1 : end]
    fields = raw[end + 2 :].split()
    seconds = (int(fields[11]) + int(fields[12])) / TICKS
    return dict(
        pid=pid,
        name=name,
        threads=int(fields[17]),
        rss=int(fields[21]) * PAGE,
        cpu=seconds,
        percent=rates.percent(("pid", pid, fields[19]), seconds),
    )


def group(path, rates, key):
    result = dict(
        available=False,
        cpu=0,
        percent=None,
        memory=0,
        peak=0,
        anon=0,
        file=0,
        processes=[],
    )
    try:
        memory = int((path / "memory.current").read_text())
        breakdown = numbers(path / "memory.stat")
        result.update(
            available=True,
            memory=memory,
            peak=int((path / "memory.peak").read_text()),
            anon=int(breakdown["anon"]),
            file=int(breakdown["file"]),
        )
        seconds = int(numbers(path / "cpu.stat")["usage_usec"]) / 1e6
        result.update(cpu=seconds, percent=rates.percent(key, seconds))
        # Descendant cgroups, if any, are already included in the unit totals.
        for members in [path / "cgroup.procs", *path.glob("**/*/cgroup.procs")]:
            for pid in members.read_text().split():
                try:
                    result["processes"].append(process(int(pid), rates))
                except (
                    FileNotFoundError,
                    ProcessLookupError,
                    PermissionError,
                    ValueError,
                    IndexError,
                ):
                    continue
    except (FileNotFoundError, ProcessLookupError):
        pass  # A unit may finish between two reads.
    return result


def total(groups):
    values = list(groups)
    percentages = [r["percent"] for r in values if r["percent"] is not None]
    return dict(
        memory=sum(r["memory"] for r in values),
        cpu=sum(r["cpu"] for r in values),
        percent=sum(percentages) if percentages or not values else None,
        processes=sum(len(r["processes"]) for r in values),
    )


def initial_reservation(row, limit):
    if limit != MEMORY_LIMIT["large"]:
        return limit
    plan = row["plan"]
    recipe = plan.get("recipe")
    # All seven targets and all sectors were measured at 54.4 eV on this revision.
    # The 50 eV partners use the same basis. Keep the 40 GiB limit for excursions.
    if plan.get("revision") == "b83c4229e4dc6b40481e7173a7a561595a29d405":
        params = plan.get("parameters", {})
        if params.get("energy") in ("50", "54.4") and params.get("model") in (
            "34", "g2", "g4", "g6", "h2", "h4", "angular"
        ):
            if recipe == "hydrogen-ladder-inner":
                # Blocks 0–1 peaked at 22.9 GiB and blocks 2–8 at 9.6 GiB.
                return (14 if params["block"] >= 2 else 30) * GIB
            if recipe == "hydrogen-ladder-low":
                # The largest of the 21 direct solves used 14.0 GiB.
                return 20 * GIB
    if recipe == "hydrogen-pair-occupation":
        # All four solves are sequential J=0. The two 46-orbital controls
        # peaked at 2.65 GiB. Keep the 40 GiB unit limit and shared burst room.
        return 6 * GIB
    if recipe in ("hex-incident", "hydrogen-response-inner"):
        return 28 * GIB
    if recipe == "hydrogen-extended-inner":
        params = plan["parameters"]
        # At J=5..32 the measured 46-orbital peaks are 5.5 and 9.5 GiB.
        # The lower partial waves reach 22.8 GiB with direct exchange.
        if 5 <= params["block"] <= 32:
            return {"radial": 8, "angular": 12}[params["model"]] * GIB
        return 28 * GIB
    if recipe == "hex-reserved-large":
        grid, j = plan["parameters"]["grid"], plan["parameters"]["j"]
        # Matched 54.4 eV grids peak below 12 GiB through these cutoffs.
        if grid in ("base", "radial", "angular") and j <= 24:
            return (16 if grid == "base" or j <= 16 else 28) * GIB
    return limit


def reservation(limit, age, usage, growth, initial=None):
    if initial is None:
        initial = limit
    floor = initial if age < WARMUP else 0
    if not usage["available"] or usage["peak"] <= 0:
        return floor or limit
    forecast = max(usage["peak"], usage["memory"] + 30 * growth)
    return min(limit, max(floor, math.ceil(forecast + max(GIB / 2, forecast / 10))))


def burst_room(jobs):
    return max((r["limit"] - r["reservation"] for r in jobs.values()), default=0)


def new_memory(available, aggregate_cap, jobs):
    # MemAvailable already excludes resident anonymous pages. Reclaimable file cache
    # can be included in MemAvailable, so it never offsets an outstanding reservation.
    promised = sum(max(0, r["reservation"] - r["anon"]) for r in jobs.values())
    reserved = sum(r["reservation"] for r in jobs.values())
    return max(
        0,
        min(available - HOST_RESERVE - promised, aggregate_cap - reserved)
        - burst_room(jobs),
    )


def physical_memory():
    return {
        line.split(":")[0]: int(line.split()[1]) * 1024
        for line in Path("/proc/meminfo").read_text().splitlines()
        if line.startswith(("MemTotal:", "MemAvailable:"))
    }


def slice_limit(total_memory):
    return max(0, total_memory - HOST_RESERVE)


def host_cpu(rates, logical):
    ticks = [int(n) for n in Path("/proc/stat").read_text().splitlines()[0].split()[1:9]]
    busy = rates.percent("host", (sum(ticks) - ticks[3] - ticks[4]) / TICKS)
    return None if busy is None else min(logical, busy / 100)


def snapshot(state, rows, rates):
    rates.start(time.monotonic())
    jobs = {}
    for row in rows:
        folder, record = launch_record(state, row)
        legacy = folder == state / "active"
        name = unit_name(row, legacy, record if record else None)
        parent = "system.slice" if legacy else "rip.slice"
        stats = group(CGROUP / parent / name, rates, (name, row["token"]))
        limit = MEMORY_LIMIT["heavy" if legacy else name.split("@")[0].removeprefix("rip-")]
        started = step_started(state, row)
        age = max(0, time.time() - started) if started is not None else 0
        if stats["available"] and limit >= MEMORY_LIMIT["large"]:
            cgroup = CGROUP / parent / name
            try:
                stats["memory_events"] = {k:int(v) for k,v in numbers(cgroup / "memory.events").items()}
                full = next(s for s in (cgroup / "memory.pressure").read_text().splitlines() if s.startswith("full "))
                stats["memory_full_avg60"] = float(dict(v.split("=") for v in full.split()[1:])["avg60"])
            except (OSError, StopIteration, KeyError, ValueError):
                pass
        growth = rates.growth(row["token"], stats["memory"])
        jobs[row["id"]] = dict(
            **stats,
            token=row["token"],
            recipe=row["plan"]["recipe"],
            unit=name,
            limit=limit,
            reservation=reservation(limit, age, stats, growth, initial_reservation(row, limit)),
            step_age=age,
        )
    services = {
        name: group(CGROUP / "system.slice" / (name + ".service"), rates, name)
        for name in ("rip-worker", "rip-web")
    }
    replica = group(CGROUP / "system.slice/rip-federated-task.service", rates, "rip-federated-task")
    experiments = list(jobs.values())
    if replica["available"]:
        experiments.append(replica)
    mem = physical_memory()
    logical = len(os.sched_getaffinity(0))
    busy = host_cpu(rates, logical)
    full = next(
        s
        for s in Path("/proc/pressure/memory").read_text().splitlines()
        if s.startswith("full ")
    )
    pressure = float(dict(item.split("=") for item in full.split()[1:])["avg10"])
    cap = slice_limit(mem["MemTotal"])
    try:
        cap = min(cap, int((CGROUP / "rip.slice/memory.max").read_text()))
    except (FileNotFoundError, ValueError):
        pass  # systemd creates the slice when its first unit starts.
    return dict(
        at=time.time(),
        logical=logical,
        cpu_ceiling=max(1, logical - 2),
        slice_slots=slice_slots(),
        cpu_busy=busy,
        load1=os.getloadavg()[0],
        pressure=pressure,
        disk_free=shutil.disk_usage(state).free,
        memory_total=mem["MemTotal"],
        memory_available=mem["MemAvailable"],
        reserve=HOST_RESERVE,
        aggregate_limit=cap,
        burst_room=burst_room(jobs),
        reserved=sum(r["reservation"] for r in jobs.values()),
        new_memory=new_memory(mem["MemAvailable"], cap, jobs),
        jobs=jobs,
        services=services,
        experiments=total(experiments),
        queue_total=total([*experiments, *services.values()]),
    )


def slice_slots():
    """Cap new single-thread jobs at the existing Linux group quota, if any."""
    try:
        quota, period = (CGROUP / "rip.slice/cpu.max").read_text().split()
        if quota != "max" and int(period) > 0:
            return max(1, math.ceil(int(quota) / int(period)))
    except (OSError, ValueError):
        pass
    return None


def launch_charge(row, covered):
    limit = MEMORY_LIMIT[memory_class(row)]
    initial = initial_reservation(row, limit)
    shared = max(covered, limit - initial)
    return initial + (shared - covered), shared


def choose(waiting, sample):
    if not waiting:
        return None, "No waiting jobs"
    if sample["disk_free"] < DISK_FLOOR:
        return None, "Waiting for free disk space"
    if sample["pressure"] >= 1:
        return None, "Waiting for host memory pressure to subside"
    if sample["cpu_busy"] is None:
        return None, "Sampling host CPU"
    if max(sample["load1"], sample["cpu_busy"]) >= sample["cpu_ceiling"]:
        return None, "Waiting for host CPU capacity"
    for row in waiting:
        charge, _ = launch_charge(row, sample.get("burst_room", 0))
        if charge <= sample["new_memory"]:
            return row, "Admitting next checkpoint"
    return None, "Waiting for unreserved host memory"


def admission_batch(waiting, sample):
    """Spend one snapshot's CPU and unreserved memory at most once per checkpoint."""
    projected = dict(sample)
    if sample['cpu_busy'] is not None:
        jobs = sample['jobs'].values()
        measured = sum(max(0, r['percent'] or 0) for r in jobs) / 100
        outside = max(0, sample['cpu_busy'] - measured)
        projected['cpu_busy'] = max(sample['load1'], sample['cpu_busy'], len(jobs) + outside)
    occupancy = Counter(job.get("recipe") for job in sample["jobs"].values())
    remaining = list(waiting)
    batch = []
    # Re-sample external work and memory pressure between bursts.
    quota = sample.get("slice_slots")
    for _ in range(8):
        if quota is not None and len(sample["jobs"]) + len(batch) >= quota:
            reason = "At host CPU quota" if remaining else "No waiting jobs"
            break
        ordered = sorted(remaining, key=lambda r: (not r.get("admitted"), occupancy[r["plan"].get("recipe")]))
        row, reason = choose(ordered, projected)
        if row is None:
            break
        batch.append(row)
        occupancy[row["plan"].get("recipe")] += 1
        remaining.remove(row)
        charge, shared = launch_charge(row, projected.get("burst_room", 0))
        projected['new_memory'] -= charge
        projected['burst_room'] = shared
        projected['cpu_busy'] += 1
    return batch, reason
