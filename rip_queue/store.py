"""Transactional queue and per-checkpoint state. The executor never opens this database."""

from contextlib import contextmanager, closing
import json
from pathlib import Path
import sqlite3
import time
import uuid


class UnknownRun(KeyError):
    pass


class Conflict(ValueError):
    pass


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def uid():
    return uuid.uuid4().hex


# A numerical gap is a completed parent. A paused or running parent stays pending.
PARENTS_READY = """NOT EXISTS (SELECT 1 FROM json_each(q.plan, '$.after') d
                    LEFT JOIN runs p ON p.id=d.value WHERE p.status IS NOT 'completed')"""
TIMED_RUNS = f"""
    SELECT runs.*, (SELECT coalesce(sum(max(0, json_extract(record,'$.ended') -
                                               json_extract(record,'$.started'))), 0)
                      FROM receipts WHERE run=runs.id) AS saved_seconds,
           CASE WHEN status='queued' THEN NOT {PARENTS_READY.replace('q.plan', 'runs.plan')}
                END AS waiting_for_parents,
           CASE WHEN step=0 AND status IN ('failed','paused','cancelled')
                THEN EXISTS (SELECT 1 FROM receipts WHERE run=runs.id) END AS has_receipt,
           (runs.attempt = (SELECT max(other.attempt) FROM runs other
                             WHERE other.family=runs.family)) AS latest
    FROM runs
"""


class Store:
    def __init__(self, path):
        self.path = Path(path)
        with closing(sqlite3.connect(path, timeout=15)) as c:
            c.execute("PRAGMA journal_mode=WAL")
            c.executescript(
                """
            CREATE TABLE IF NOT EXISTS control(id INTEGER PRIMARY KEY, paused INTEGER DEFAULT 0,
              heartbeat REAL DEFAULT 0, message TEXT DEFAULT '');
            INSERT OR IGNORE INTO control(id) VALUES(1);
            CREATE TABLE IF NOT EXISTS runs(
              id TEXT PRIMARY KEY, family TEXT NOT NULL, attempt INTEGER NOT NULL, plan TEXT NOT NULL,
              status TEXT NOT NULL DEFAULT 'queued', intent TEXT NOT NULL DEFAULT 'run', step INTEGER NOT NULL DEFAULT 0,
              token TEXT, created REAL NOT NULL, updated REAL NOT NULL, ended REAL,
              verdict TEXT, detail TEXT DEFAULT '', pinned INTEGER DEFAULT 0, acknowledged INTEGER DEFAULT 0,
              cpu REAL DEFAULT 0, rss INTEGER DEFAULT 0, raw_bytes INTEGER DEFAULT 0,
              evidence_bytes INTEGER DEFAULT 0, purged INTEGER DEFAULT 0, UNIQUE(family,attempt));
            CREATE TABLE IF NOT EXISTS studies(id TEXT PRIMARY KEY, created REAL NOT NULL, spec TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS requests(key TEXT PRIMARY KEY, payload TEXT NOT NULL, result TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS receipts(run TEXT, token TEXT, step INTEGER, record TEXT, PRIMARY KEY(run,token));
            """
            )
            # Migrate the live single-slot queue in the same writer transaction on
            # both service entry points. Existing plans, tokens and receipts survive.
            c.execute("BEGIN IMMEDIATE")
            with c:
                if "parallel_limit" not in {
                    r[1] for r in c.execute("PRAGMA table_info(control)")
                }:
                    c.execute(
                        "ALTER TABLE control ADD parallel_limit INTEGER NOT NULL DEFAULT -1"
                    )
                if "admitted" not in {
                    r[1] for r in c.execute("PRAGMA table_info(runs)")
                }:
                    c.execute(
                        "ALTER TABLE runs ADD admitted INTEGER NOT NULL DEFAULT 0"
                    )
                    c.execute("UPDATE runs SET admitted=1 WHERE status='running'")
                if "parent_blocked" not in {
                    r[1] for r in c.execute("PRAGMA table_info(runs)")
                }:
                    c.execute("ALTER TABLE runs ADD parent_blocked INTEGER NOT NULL DEFAULT 0")
                    # Recognize the scheduler's pre-migration failure message, never a physics receipt.
                    c.execute("""UPDATE runs AS q SET parent_blocked=1 WHERE status='failed' AND step=0
                                 AND EXISTS (SELECT 1 FROM json_each(q.plan,'$.after')
                                             WHERE q.detail='Predecessor did not complete: ' || value)
                                 AND NOT EXISTS (SELECT 1 FROM receipts WHERE run=q.id)""")
                if "execution_host" not in {r[1] for r in c.execute("PRAGMA table_info(runs)")}:
                    c.execute("ALTER TABLE runs ADD execution_host TEXT")
                    c.execute("ALTER TABLE runs ADD lease_until REAL")
                c.execute(
                    "CREATE INDEX IF NOT EXISTS admitted_runs ON runs(admitted) WHERE admitted=1"
                )
                c.execute("DROP INDEX IF EXISTS one_active")
                c.execute(
                    "CREATE INDEX IF NOT EXISTS run_status ON runs(status,created,id)"
                )

    @contextmanager
    def connection(self, write=False):
        with closing(sqlite3.connect(self.path, timeout=15)) as c:
            c.row_factory = sqlite3.Row
            if write:
                c.execute("BEGIN IMMEDIATE")
            with c:
                yield c

    @staticmethod
    def _row(c, job):
        r = c.execute("SELECT * FROM runs WHERE id=?", (job,)).fetchone()
        if r is None:
            raise UnknownRun("Unknown attempt")
        return r

    @staticmethod
    def _unpack(row):
        result = dict(row)
        result["plan"] = json.loads(result["plan"])
        return result

    @staticmethod
    def _existing(c, key, payload):
        if not key:
            return None
        r = c.execute(
            "SELECT payload,result FROM requests WHERE key=?", (key,)
        ).fetchone()
        if r and r["payload"] != payload:
            raise Conflict("Submission key already belongs to a different request")
        return r["result"] if r else None

    @staticmethod
    def _remember(c, key, payload, result):
        if key:
            c.execute("INSERT INTO requests VALUES(?,?,?)", (key, payload, result))

    def submission(self, key, request):
        with self.connection() as c:
            return self._existing(c, key, encode(request))

    def submit(self, plan, key=None, request=None):
        payload = encode(plan if request is None else request)
        with self.connection(True) as c:
            existing = self._existing(c, key, payload)
            if existing:
                return existing
            parents = plan.get('after', [])
            if not isinstance(parents, list) or len(parents) > 512 or any(
                not isinstance(p, str) or len(p) != 32 for p in parents
            ) or len(set(parents)) != len(parents):
                raise ValueError('Supply up to 512 distinct predecessor attempt IDs')
            for parent in parents:
                self._row(c, parent)
            job = uid()
            now = time.time()
            c.execute(
                "INSERT INTO runs(id,family,attempt,plan,created,updated) VALUES(?,?,1,?,?,?)",
                (job, job, encode(plan), now, now),
            )
            self._remember(c, key, payload, job)
            return job

    def get(self, job):
        with self.connection() as c:
            return self._unpack(self._row(c, job))

    def list(self):
        with self.connection() as c:
            return [
                self._unpack(r)
                for r in c.execute("SELECT * FROM runs ORDER BY created DESC")
            ]

    def control(self):
        with self.connection() as c:
            values = dict(c.execute("SELECT * FROM control WHERE id=1").fetchone())
            if values["parallel_limit"] == -1:
                values["parallel_limit"] = None
            return values

    def queue_pause(self, paused):
        with self.connection(True) as c:
            c.execute("UPDATE control SET paused=? WHERE id=1", (int(paused),))

    def set_limit(self, limit):
        if limit is not None and (type(limit) is not int or not 0 <= limit < 2**53):
            raise ValueError("Choose a nonnegative whole number or unlimited")
        with self.connection(True) as c:
            c.execute(
                "UPDATE control SET parallel_limit=? WHERE id=1",
                (-1 if limit is None else limit,),
            )

    def heartbeat(self, message):
        with self.connection(True) as c:
            c.execute(
                "UPDATE control SET heartbeat=?,message=? WHERE id=1",
                (time.time(), message),
            )

    def action(self, job, verb, key=None):
        payload = encode([job, verb])
        with self.connection(True) as c:
            existing = self._existing(c, key, payload)
            if existing:
                return existing
            r = self._row(c, job)
            state = r["status"]
            now = time.time()
            result = job
            latest = c.execute(
                "SELECT max(attempt) FROM runs WHERE family=?", (r["family"],)
            ).fetchone()[0]
            if (
                verb in ("pause", "hold", "resume", "cancel", "restart")
                and r["attempt"] != latest
            ):
                raise Conflict("A newer attempt already exists")
            if verb == "restart":
                result = uid()
                c.execute(
                    "INSERT INTO runs(id,family,attempt,plan,created,updated) VALUES(?,?,?,?,?,?)",
                    (result, r["family"], latest + 1, r["plan"], now, now),
                )
                if state in ("queued", "paused", "running") or r["parent_blocked"]:
                    self._stop(c, r, "cancel", now)
            elif verb in ("pause", "hold", "cancel"):
                if state not in ("queued", "running", "paused") and not r["parent_blocked"]:
                    raise Conflict("This attempt has already ended")
                self._stop(c, r, verb, now)
            elif verb == "resume":
                if (
                    r["purged"]
                    or state == "completed"
                    or (state == "running" and r["intent"] == "cancel")
                ):
                    raise Conflict("Start a fresh attempt to repeat this work")
                state = "running" if state == "running" else "queued"
                c.execute(
                    "UPDATE runs SET status=?,intent='run',updated=?,ended=NULL,detail='',parent_blocked=0 WHERE id=?",
                    (state, now, job),
                )
            elif verb in ("pin", "unpin", "acknowledge"):
                if verb == "acknowledge":
                    if state != "completed":
                        raise Conflict("Only completed evidence can be acknowledged")
                    c.execute("UPDATE runs SET acknowledged=1 WHERE id=?", (job,))
                else:
                    c.execute(
                        "UPDATE runs SET pinned=? WHERE id=?", (int(verb == "pin"), job)
                    )
            else:
                raise ValueError("Unknown control")
            self._remember(c, key, payload, result)
            return result

    @staticmethod
    def _stop(c, r, intent, now):
        state = r["status"]
        if state == "running" and r["intent"] == "cancel" and intent != "cancel":
            raise Conflict("Cancellation is already in progress")
        if state != "running":
            state = "cancelled" if intent == "cancel" else "paused"
        c.execute(
            "UPDATE runs SET status=?,intent=?,updated=?,ended=?,admitted=?,parent_blocked=0 WHERE id=?",
            (
                state,
                intent,
                now,
                now if state == "cancelled" else None,
                int(state == "running"),
                r["id"],
            ),
        )

    def by_status(self, status):
        with self.connection() as c:
            return [
                self._unpack(r)
                for r in c.execute(
                    "SELECT * FROM runs WHERE status=? ORDER BY created,id", (status,)
                )
            ]

    def ready(self):
        """Propagate terminal execution failures, and select runnable continuations and jobs."""
        with self.connection(True) as c:
            broken = c.execute("""SELECT q.id, min(p.id) AS parent FROM runs q,
                json_each(q.plan,'$.after') d JOIN runs p ON p.id=d.value
                WHERE q.status='queued' AND p.status IN ('failed','cancelled') GROUP BY q.id""").fetchall()
            now = time.time()
            for row in broken:
                c.execute("""UPDATE runs SET status='failed', pinned=1, admitted=0, parent_blocked=1,
                          updated=?, ended=?, detail=? WHERE id=? AND status='queued'""",
                          (now, now, 'Predecessor did not complete: '+row['parent'], row['id']))
            c.execute(f"""UPDATE runs AS q SET status='queued', updated=?, ended=NULL, parent_blocked=0,
                              detail='All predecessors completed after recovery'
                          WHERE parent_blocked=1 AND status='failed' AND intent='run'
                          AND attempt=(SELECT max(attempt) FROM runs newest WHERE newest.family=q.family)
                          AND {PARENTS_READY}""", (now,))
            return [self._unpack(r) for r in c.execute(
                f"SELECT q.* FROM runs q WHERE q.status='queued' AND {PARENTS_READY} ORDER BY created,id")]

    def active_runs(self):
        return self.by_status("running")

    def claim(self, job=None, *, host=None, lease_seconds=0):
        with self.connection(True) as c:
            return self.claim_locked(c, job, host, lease_seconds)

    def claim_locked(self, c, job, host, lease_seconds):
        control = c.execute("SELECT paused,parallel_limit FROM control").fetchone()
        if control["paused"]:
            return None
        limit = control["parallel_limit"]
        room = (
            limit == -1
            or c.execute("SELECT count(*) FROM runs WHERE admitted=1").fetchone()[0]
            < limit
        )
        r = c.execute(
            f"SELECT q.id FROM runs q WHERE q.status='queued' AND (? IS NULL OR q.id=?) AND (admitted=1 OR ?) AND {PARENTS_READY} ORDER BY admitted DESC,created,id LIMIT 1",
            (job, job, room),
        ).fetchone()
        if not r:
            return None
        c.execute(
            "UPDATE runs SET status='running',admitted=1,token=?,updated=?,execution_host=?,lease_until=? WHERE id=?",
            (uid(), time.time(), host, time.time()+lease_seconds if host else None, r["id"]),
        )
        return self._unpack(self._row(c, r["id"]))

    def interrupted(self, job, token, reason):
        with self.connection(True) as c:
            r = self._row(c, job)
            if r["token"] != token or r["status"] != "running":
                return
            self.interrupt_locked(c, r, reason)

    @staticmethod
    def interrupt_locked(c, r, reason):
        job = r["id"]
        state = {
            "cancel": "cancelled",
            "hold": "paused",
            "pause": "paused",
            "run": "queued",
        }[r["intent"]]
        now = time.time()
        c.execute(
            "UPDATE runs SET status=?,token=NULL,detail=?,updated=?,ended=?,admitted=? WHERE id=?",
            (
                state,
                reason,
                now,
                now if state == "cancelled" else None,
                int(state == "queued"),
                job,
            ),
        )

    def settle(self, job, token, record):
        with self.connection(True) as c:
            return self.settle_locked(c, job, token, record)

    def settle_locked(self, c, job, token, record):
        r = self._row(c, job)
        if r["status"] != "running" or r["token"] != token:
            return False
        now = time.time()
        step = r["step"]
        verdict = r["verdict"]
        c.execute(
            "INSERT INTO receipts VALUES(?,?,?,?)",
            (job, token, step, encode(record)),
        )
        if record.get("verdict") == "gap" or not verdict:
            verdict = record.get("verdict") or verdict
        if r["intent"] == "cancel":
            status = "cancelled"
        elif not record["ok"]:
            status = "failed"
        else:
            step += 1
            if step == len(json.loads(r["plan"])["steps"]):
                status = "completed"
            elif r["intent"] in ("hold", "pause"):
                status = "paused"
            else:
                status = "queued"
        c.execute(
            """UPDATE runs SET status=?,step=?,token=NULL,updated=?,ended=?,verdict=?,detail=?,
                  pinned=max(pinned,?),cpu=cpu+?,rss=max(rss,?),admitted=? WHERE id=?""",
            (
                status,
                step,
                now,
                now if status in ("completed", "cancelled", "failed") else None,
                verdict,
                record.get("detail", ""),
                int(status == "failed" or verdict == "gap"),
                record.get("cpu", 0),
                record.get("rss", 0),
                int(status == "queued"),
                job,
            ),
        )
        return True

    def receipts(self, job):
        with self.connection() as c:
            self._row(c, job)
            return [
                dict(step=r["step"], **json.loads(r["record"]))
                for r in c.execute(
                    "SELECT step,record FROM receipts WHERE run=? ORDER BY rowid",
                    (job,),
                )
            ]

    def timed_runs(self, job=None):
        """Read the run state and saved checkpoint durations in one SQLite snapshot."""
        query = TIMED_RUNS
        args = ()
        if job is not None:
            query += " WHERE id=?"
            args = (job,)
        with self.connection() as c:
            rows = [
                self._unpack(r)
                for r in c.execute(query + " ORDER BY created DESC", args)
            ]
        if job is not None and not rows:
            raise UnknownRun("Unknown attempt")
        return rows

    @staticmethod
    def running_by_host(c):
        return dict(c.execute("""SELECT coalesce(execution_host,'brain'), count(*)
                                 FROM runs WHERE status='running' GROUP BY 1"""))

    def dashboard_page(self, page, limit, reclaimable_before, view="all"):
        """Read the requested rows and queue-wide totals from the same snapshot."""
        filters = {"all": "1", "queue": "status IN ('queued','running')",
                   "waiting": "status='queued'", "history": "status NOT IN ('running','queued','paused')",
                   "paused": "status='paused'"}
        params = ()
        if view in ("brain", "brain-d1", "brain-d2"):
            condition = "status='running' AND coalesce(execution_host,'brain')=?"
            params = (view,)
        elif view in filters:
            condition = filters[view]
        else:
            raise ValueError("Unknown queue view")
        with self.connection() as c:
            c.execute("BEGIN")
            totals = dict(c.execute("""
                SELECT count(*) AS total,
                       count(*) FILTER (WHERE status='running') AS running,
                       count(*) FILTER (WHERE status='queued') AS queued,
                       coalesce(sum(raw_bytes), 0) AS raw,
                       coalesce(sum(evidence_bytes), 0) AS evidence,
                       coalesce(sum(raw_bytes + evidence_bytes) FILTER (WHERE pinned), 0) AS pinned,
                       coalesce(sum(raw_bytes) FILTER (
                           WHERE acknowledged AND NOT pinned AND status='completed'
                                 AND ended > 0 AND ended <= ?), 0) AS reclaimable
                FROM runs
            """, (reclaimable_before,)).fetchone())
            totals["by_host"] = self.running_by_host(c)
            total = totals["total"] if view == "all" else c.execute(
                f"SELECT count(*) FROM runs WHERE {condition}", params).fetchone()[0]
            totals["matching"] = total
            page = min(page, max(1, (total + limit - 1) // limit))
            rows = [self._unpack(r) for r in c.execute(TIMED_RUNS + f" WHERE {condition}" + """
                ORDER BY CASE status WHEN 'running' THEN 0 WHEN 'queued' THEN 1 ELSE 2 END,
                         created DESC, id DESC
                LIMIT ? OFFSET ?
            """, (*params, limit, (page - 1) * limit))]
        return rows, page, totals

    def sizes(self, job, raw, evidence):
        with self.connection(True) as c:
            c.execute(
                "UPDATE runs SET raw_bytes=?,evidence_bytes=? WHERE id=?",
                (raw, evidence, job),
            )
