"""Linux process budget shared by project test runs and sparse collision solves."""

import errno
import os
import sys
import time

SLOTS = 4
LOCK_PATH = "/tmp/relative-infinity-project-compute-v1.lock"
THREAD_SETTINGS = (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)
_descriptor = None
_owner_pid = None
_exclusive = False


def in_container():
    return sys.platform.startswith("linux") and (
        bool(os.environ.get("container"))
        or any(
            os.path.exists(path)
            for path in ("/run/systemd/container", "/.dockerenv", "/run/.containerenv")
        )
    )


def solver_workers(requested):
    if requested < 1:
        raise ValueError("A positive solver worker count is required")
    if in_container():
        enter(exclusive=True)
        return 1
    return requested


def limit_native_threads():
    if in_container():
        for setting in THREAD_SETTINGS:
            os.environ[setting] = "1"


def try_acquire(fd, *, exclusive=False):
    """Atomically reserve one free byte, or the whole four-byte range."""
    import fcntl

    length = SLOTS if exclusive else 1
    for start in range(SLOTS - length + 1):
        try:
            fcntl.lockf(fd, fcntl.LOCK_EX | fcntl.LOCK_NB, length, start)
        except OSError as exc:
            if exc.errno not in (errno.EACCES, errno.EAGAIN):
                raise
        else:
            return True
    return False


def _open_lock():
    # A host-local file coordinates separate sessions and worktrees. Never unlink
    # a live lock file. The kernel releases record locks when their process exits.
    flags = os.O_RDWR | os.O_CLOEXEC | os.O_NOFOLLOW
    try:
        fd = os.open(LOCK_PATH, flags | os.O_CREAT | os.O_EXCL, 0o666)
    except FileExistsError:
        return os.open(LOCK_PATH, flags)
    os.fchmod(fd, 0o666)
    return fd


def enter(*, exclusive=False):
    """Hold the reservation until process exit, including when a job is killed."""
    global _descriptor, _owner_pid, _exclusive
    if not in_container():
        return
    import fcntl

    pid = os.getpid()
    if _descriptor is not None:
        if _owner_pid == pid and (_exclusive or not exclusive):
            return
        os.close(_descriptor)
        _descriptor = None
    limit_native_threads()
    fd = _open_lock()
    try:
        # A separate byte admits one waiter at a time. Successive short jobs
        # cannot keep taking newly released slots ahead of an exclusive solve.
        fcntl.lockf(fd, fcntl.LOCK_EX, 1, SLOTS)
        try:
            if exclusive:
                fcntl.lockf(fd, fcntl.LOCK_EX, SLOTS)
            else:
                while not try_acquire(fd):
                    time.sleep(0.1)
        finally:
            fcntl.lockf(fd, fcntl.LOCK_UN, 1, SLOTS)
    except BaseException:
        os.close(fd)
        raise
    _descriptor, _owner_pid, _exclusive = fd, pid, exclusive
