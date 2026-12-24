from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from . import capacity
from .store import Store
from .test_queue import PLAN
from . import reports, worker
from .data import save
from unittest.mock import patch


class CapacityTests(unittest.TestCase):
    def test_brain_rotates_equal_occupancy_across_polls(self):
        rows = [dict(id=str(j), plan=dict(recipe=name), admitted=False)
                for j,name in enumerate(("a","a","b","b","c","d","check"))]
        turns = {}
        selected = []
        for _ in range(5):
            job = worker.by_last_turn(rows, turns)[0]
            selected.append(job["id"])
            rows.remove(job)
            worker.record_turn(turns,job)
        self.assertEqual(selected, ["0","2","4","5","6"])
        rows[1]["admitted"] = True
        self.assertEqual(worker.by_last_turn(rows,turns)[0]["id"],"3")

    def test_occupation_starts_with_measured_zero_wave_reservation(self):
        g = capacity.GIB
        job = dict(plan=dict(recipe="hydrogen-pair-occupation", memory_class="large",
                             parameters=dict(model="angular", energy="54.4")))
        self.assertEqual(capacity.initial_reservation(job, 40*g), 6*g)
        self.assertEqual(capacity.launch_charge(job, 34*g), (6*g, 34*g))

    def test_suspension_recipes_can_start_beside_a_warm_inner_sector(self):
        g = capacity.GIB
        def job(recipe, **parameters):
            return dict(id=str(parameters), plan=dict(
                recipe=recipe, memory_class="large", parameters=parameters))

        angular = job("hydrogen-extended-inner", model="angular", block=7)
        radial = job("hydrogen-extended-inner", model="radial", block=7)
        hex_wave = job("hex-reserved-large", grid="radial", j=24)
        sample = dict(new_memory=33*g, burst_room=29*g, cpu_busy=7, load1=5,
                      cpu_ceiling=30, pressure=0, disk_free=200*g, jobs={})
        self.assertEqual(capacity.admission_batch([angular, radial, hex_wave], sample)[0],
                         [angular, radial])
        for row, initial in ((angular, 12), (radial, 8), (hex_wave, 28),
                             (job("hydrogen-extended-inner", model="angular", block=4), 28),
                             (job("hex-reserved-large", grid="base", j=23), 16),
                             (job("hex-reserved-large", grid="radial", j=32), 40)):
            self.assertEqual(capacity.initial_reservation(row, 40*g), initial*g)
            self.assertEqual(capacity.launch_charge(row, 0), (40*g, (40-initial)*g))
            self.assertEqual(capacity.memory_class(row), "large")

    def test_compact_reductions_fit_their_hard_limit_behind_live_solvers(self):
        mib = 2 ** 20
        queued = dict(id="old", plan=dict(recipe="hydrogen-encounter-spectrum", memory_class="light"))
        compact = dict(id="new", plan=dict(recipe="another-reducer", memory_class="compact"))
        light = dict(id="other", plan=dict(recipe="normal-light-job", memory_class="light"))
        sample = dict(new_memory=520*mib, burst_room=8*capacity.GIB, cpu_busy=1, load1=1,
                      cpu_ceiling=30, pressure=0, disk_free=200*capacity.GIB, jobs={})
        self.assertEqual(capacity.admission_batch([light, queued, compact], sample)[0], [queued])
        self.assertIsNone(capacity.choose([queued], sample | dict(new_memory=511*mib))[0])
        self.assertEqual(capacity.unit_name(queued, launched={"memory_class":"light"}), "rip-light@old.service")

    def test_reserve_four_gib_for_outer_hydrogen_and_keep_started_units(self):
        outer = dict(id="old", plan=dict(recipe="hydrogen-forecast-outer", memory_class="heavy"))
        inner = dict(id="inner", plan=dict(recipe="hydrogen-forecast-inner", memory_class="heavy"))
        self.assertEqual(capacity.launch_charge(outer, 0), (4*capacity.GIB, 0))
        self.assertEqual(capacity.launch_charge(inner, 0), (12*capacity.GIB, 0))
        self.assertEqual(capacity.unit_name(outer, launched={"memory_class":"heavy"}), "rip-heavy@old.service")

    def test_large_hydrogen_jobs_share_only_one_growth_allowance(self):
        g = capacity.GIB
        jobs = [dict(id=str(j), plan=dict(recipe="hex-incident",
                    parameters=dict(grid="base", j=j))) for j in (30, 31, 32)]
        sample = dict(new_memory=68*g, burst_room=0, cpu_busy=1, load1=1,
                      cpu_ceiling=30, pressure=0, disk_free=200*g, jobs={})
        # 28 + 28 GiB forecast and 12 GiB available for either unit to reach 40.
        self.assertEqual(capacity.admission_batch(jobs, sample)[0], jobs[:2])
        self.assertEqual(capacity.admission_batch(jobs, sample | dict(new_memory=67*g))[0], jobs[:1])
        self.assertIsNone(capacity.choose(jobs, sample | dict(new_memory=39*g))[0])
        live = sample | dict(new_memory=34*g, burst_room=18*g)
        self.assertEqual(capacity.choose(jobs, live)[0], jobs[0])
        unknown = dict(id="other", plan=dict(recipe="other", memory_class="large"))
        self.assertIsNone(capacity.choose([unknown], live)[0])
        usage = dict(available=True, memory=32*g, peak=32*g)
        self.assertAlmostEqual(capacity.reservation(40*g, 3, usage, 0, 28*g)/g, 35.2)
        self.assertEqual(capacity.reservation(40*g, 3, usage, g, 28*g), 40*g)
        self.assertEqual(capacity.reservation(40*g, 3, usage | dict(peak=0), 0, 28*g), 28*g)

    def test_archived_eighth_detector_reserves_the_measured_light_class(self):
        for energy, expected in (("30", "heavy"), ("40", "heavy"), ("50", "light"), ("54.4", "light")):
            plan = dict(recipe="hydrogen-eighth-transfer", memory_class="heavy", parameters={"energy": energy})
            self.assertEqual(capacity.memory_class({"plan": plan}), expected)

    def test_hex_peak_memory_and_live_units_across_a_service_update(self):
        def row(grid, j):
            return {"id": "a", "plan": {"recipe": "hex-incident", "parameters": {"j": j, "grid": grid}}}

        for grid, j in [("base", 16), ("joint", 7), ("radial", 8)]:
            self.assertEqual(capacity.memory_class(row(grid, j)), "heavy")
        for grid, j in [("base", 30), ("joint", 12), ("radial", 16), ("angular", 16)]:
            r = row(grid, j)
            self.assertEqual(capacity.memory_class(r), "large")
            self.assertEqual(capacity.unit_name(r, launched={}), "rip-heavy@a.service")
            self.assertEqual(capacity.unit_name(r, launched={"memory_class": "large"}), "rip-large@a.service")

    def test_limit_is_transactional_persistent_and_only_affects_next_admission(self):
        with TemporaryDirectory() as temp:
            path = Path(temp) / "queue.sqlite"
            store = Store(path)
            store.set_limit(2)
            for _ in range(5):
                store.submit(PLAN)
            with ThreadPoolExecutor(4) as pool:
                claims = list(pool.map(lambda _: store.claim(), range(4)))
            self.assertEqual(len([r for r in claims if r]), 2)
            store.set_limit(1)
            self.assertEqual(len(store.active_runs()), 2)
            self.assertIsNone(Store(path).claim())
            for invalid in [True, -1, 2**53, 2.5]:
                with self.assertRaises(ValueError):
                    store.set_limit(invalid)
            store.set_limit(32)
            store.queue_pause(True)
            self.assertIsNone(store.claim())

    def test_light_job_can_fit_behind_heavy_with_unconsumed_reservations(self):
        g = capacity.GIB
        jobs = {
            "a": dict(limit=12 * g, reservation=12 * g, anon=7 * g),
            "b": dict(limit=12 * g, reservation=12 * g, anon=0),
        }
        self.assertEqual(capacity.HOST_RESERVE, 16 * g)
        self.assertEqual(capacity.slice_limit(124 * g), 108 * g)
        self.assertEqual(capacity.new_memory(40 * g, 108 * g, jobs), 7 * g)
        self.assertEqual(capacity.new_memory(100 * g, 25 * g, jobs), g)
        rows = [dict(id="h", plan={}), dict(id="l", plan={"memory_class": "light"})]
        snap = dict(
            new_memory=7 * g,
            cpu_busy=2,
            load1=3,
            cpu_ceiling=30,
            pressure=0,
            disk_free=200 * g,
        )
        self.assertEqual(capacity.choose(rows, snap)[0]["id"], "l")
        for changed in [
            dict(cpu_busy=31),
            dict(load1=31),
            dict(pressure=3),
            dict(disk_free=50 * g),
            dict(new_memory=g),
        ]:
            self.assertIsNone(capacity.choose(rows, snap | changed)[0])

    def test_ladder_reservations_follow_the_measured_revision_and_keep_shared_burst_room(self):
        g = capacity.GIB
        plan = dict(recipe="hydrogen-ladder-inner", memory_class="large",
                    revision="b83c4229e4dc6b40481e7173a7a561595a29d405",
                    parameters={"energy":"50","model":"angular","block":2})
        row = dict(plan=plan)
        self.assertEqual(capacity.launch_charge(row, 0), (40*g, 26*g))
        self.assertEqual(capacity.launch_charge(row, 30*g), (14*g, 30*g))
        for recipe,block,expected in (("hydrogen-ladder-inner",1,30),("hydrogen-ladder-low",0,20)):
            other = dict(plan=plan | {"recipe":recipe,"parameters":plan["parameters"] | {"block":block}})
            self.assertEqual(capacity.initial_reservation(other,40*g),expected*g)
        self.assertEqual(capacity.launch_charge(dict(plan=plan | {"revision":"new"}),30*g),(40*g,30*g))

    def test_batch_reserves_each_new_core_and_memory_before_next_start(self):
        g = capacity.GIB
        rows = [dict(id=str(i), plan={'memory_class': 'light'}) for i in range(12)]
        sample = dict(new_memory=9*g, cpu_busy=4, load1=3, cpu_ceiling=10,
                      pressure=0, disk_free=200*g, jobs={str(i): {'percent': 50} for i in range(4)})
        batch, _ = capacity.admission_batch(rows, sample)
        self.assertEqual(batch, rows[:4])
        batch, _ = capacity.admission_batch(rows, sample | {'jobs': {str(i): {'percent': 0} for i in range(5)}})
        self.assertEqual(batch, rows[:1])
        batch, _ = capacity.admission_batch(rows, sample | {'pressure': 1})
        self.assertEqual(batch, [])

    def test_backlog_starts_competing_physics_before_another_copy_of_a_busy_recipe(self):
        rows = [dict(id=str(i), plan={'recipe':r,'memory_class':'light'},admitted=int(i==4))
                for i,r in enumerate(('hydrogen','hydrogen','clocks','lunar','hydrogen'))]
        sample=dict(new_memory=10*capacity.GIB,cpu_busy=1,load1=1,cpu_ceiling=9,pressure=0,
                    disk_free=200*capacity.GIB,jobs={'active':{'percent':100,'recipe':'hydrogen'}})
        batch, _=capacity.admission_batch(rows,sample)
        self.assertEqual([r['id'] for r in batch],['4','2','3','0','1'])

    def test_unlimited_backlog_and_graceful_drain_across_steps(self):
        with TemporaryDirectory() as temp:
            path = Path(temp) / "queue.sqlite"
            store = Store(path)
            self.assertIsNone(store.control()["parallel_limit"])
            running = store.submit(PLAN)
            first = store.claim(running)
            store.set_limit(0)
            for _ in range(1024):
                store.submit(PLAN)
            self.assertEqual(len(store.by_status("queued")), 1024)
            self.assertIsNone(store.claim())
            store.settle(running, first["token"], dict(ok=True))
            store = Store(path)
            self.assertEqual(store.control()["parallel_limit"], 0)
            continuation = store.claim()
            self.assertEqual((continuation["id"], continuation["step"]), (running, 1))
            store.settle(running, continuation["token"], dict(ok=True))
            self.assertIsNone(store.claim())
            store.set_limit(None)
            self.assertIsNotNone(store.claim())
            store.set_limit(1024)
            self.assertEqual(store.control()["parallel_limit"], 1024)

    def test_after_two_minutes_reclaims_measured_memory_with_shared_spike_allowance(
        self,
    ):
        g = capacity.GIB
        use = dict(available=True, memory=7 * g, peak=8 * g)
        self.assertEqual(capacity.reservation(12 * g, 119.9, use, 0), 12 * g)
        mature = capacity.reservation(12 * g, 120, use, 0)
        self.assertAlmostEqual(mature / g, 8.8)
        self.assertEqual(capacity.reservation(12 * g, 180, use, g), 12 * g)
        self.assertEqual(
            capacity.reservation(12 * g, 180, use | dict(available=False), 0), 12 * g
        )
        jobs = {k: dict(anon=7 * g, limit=12 * g, reservation=mature) for k in range(4)}
        self.assertEqual(capacity.burst_room(jobs), 12 * g - mature)
        self.assertAlmostEqual(capacity.new_memory(62 * g, 108 * g, jobs) / g, 35.6)

    def test_elapsed_includes_queue_time_and_checkpoint_time_excludes_it(self):
        with TemporaryDirectory() as temp, patch.object(
            reports.catalog, "STATE", Path(temp)
        ):
            store = Store(Path(temp) / "queue.sqlite")
            with patch("rip_queue.store.time.time", return_value=100):
                job = store.submit(PLAN)
            a = store.claim(job)
            store.settle(job, a["token"], dict(ok=True, started=130, ended=180))
            b = store.claim(job)
            marker = Path(temp) / "runs" / job / "receipts" / (b["token"] + ".started")
            marker.parent.mkdir(parents=True)
            marker.touch()
            os.utime(marker, (240, 240))
            timing = reports.display(store.timed_runs(job)[0], 300)["timing"]
            self.assertEqual(
                (timing["elapsed_seconds"], timing["checkpoint_seconds"]), (200, 110)
            )
            with patch("rip_queue.store.time.time", return_value=320):
                store.settle(job, b["token"], dict(ok=True, started=240, ended=320))
            done = reports.display(store.timed_runs(job)[0], 1000)["timing"]
            self.assertEqual(
                (done["elapsed_seconds"], done["checkpoint_seconds"]), (220, 130)
            )

    def test_cpu_rates_match_elapsed_time_and_distinguish_pid_reuse(self):
        rates = capacity.Rates()
        rates.start(10.0)
        self.assertIsNone(rates.percent(("pid", 27, 8), 1.0))
        rates.start(12.0)
        self.assertEqual(rates.percent(("pid", 27, 8), 2.0), 50.0)
        self.assertIsNone(rates.percent(("pid", 27, 9), 2.0))
        rates.start(15.0)
        self.assertIsNone(rates.percent(("pid", 27, 8), 0.1))

    def test_per_run_telemetry_and_process_memory_do_not_cross_attempts(self):
        with TemporaryDirectory() as temp:
            path = Path(temp)
            for name, value in {
                "memory.current": "1048576",
                "memory.peak": "2097152",
                "memory.stat": "anon 524288\nfile 524288",
                "cpu.stat": "usage_usec 2100000",
                "cgroup.procs": str(os.getpid()),
            }.items():
                (path / name).write_text(value)
            rates = capacity.Rates()
            rates.start(1)
            capacity.group(path, rates, "unit")
            rates.start(3)
            (path / "cpu.stat").write_text("usage_usec 3100000")
            reading = capacity.group(path, rates, "unit")
            self.assertEqual(
                (reading["percent"], reading["memory"], reading["anon"]),
                (50, 1048576, 524288),
            )
            self.assertEqual(reading["processes"][0]["pid"], os.getpid())
            self.assertGreater(reading["processes"][0]["rss"], 0)
            row = dict(id="one", status="running", token="new")
            self.assertIsNone(reports.live_job(row, {"one": dict(token="old")}))
            self.assertEqual(
                reports.live_job(row, {"one": dict(token="new", **reading)}), reading
            )

    def test_legacy_and_template_checkpoints_reconcile_separately_after_restart(self):
        with TemporaryDirectory() as temp:
            state = Path(temp)
            store = Store(state / "queue.sqlite")
            ids = [store.submit(PLAN) for _ in range(2)]
            a, b = [store.claim(job) for job in ids]
            save(state / "active/launch.json", dict(token=a["token"], boot="same"))
            save(
                state / "active" / b["id"] / "launch.json",
                dict(token=b["token"], boot="same"),
            )
            save(
                state / "runs" / b["id"] / "receipts" / (b["token"] + ".json"),
                dict(ok=True),
            )
            b_unit = capacity.unit_name(b)

            def status(name):
                return dict(
                    ActiveState="inactive" if name == b_unit else "active",
                    Result="success",
                )

            with patch.object(worker, "STATE", state), patch.object(
                worker, "unit", side_effect=status
            ):
                worker.tick(store)
            self.assertEqual(store.get(a["id"])["token"], a["token"])
            self.assertEqual(store.get(b["id"])["step"], 1)


class SliceBudgetTests(unittest.TestCase):
    def test_existing_cpu_quota_limits_new_claims_only(self):
        with TemporaryDirectory() as d, patch.object(capacity,"CGROUP",Path(d)):
            target=Path(d)/"rip.slice/cpu.max"
            target.parent.mkdir()
            self.assertIsNone(capacity.slice_slots())
            target.write_text("max 100000")
            self.assertIsNone(capacity.slice_slots())
            target.write_text("400000 100000")
            self.assertEqual(capacity.slice_slots(),4)
            sample=dict(cpu_busy=3, load1=4, cpu_ceiling=30,pressure=0,
                disk_free=200*capacity.GIB,new_memory=55*capacity.GIB,
                slice_slots=capacity.slice_slots(),
                jobs={i:{"percent":50} for i in range(3)})
            jobs=[dict(id=str(n),plan=dict(recipe="trial",memory_class="light")) for n in range(3)]
            self.assertEqual(capacity.admission_batch(jobs,sample)[0],jobs[:1])
            sample["jobs"][4]=dict(percent=40)
            self.assertEqual(capacity.admission_batch(jobs,sample)[0],[])
            self.assertEqual(capacity.admission_batch(jobs,dict(sample,slice_slots=None))[0],jobs)
