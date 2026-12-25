"""Exclusive admission on the Blender main thread. Acquire *before* starting a helper."""
from contextlib import contextmanager

_owner = None


class Busy(RuntimeError):
    pass


class Lease:
    def __init__(self, preempt=None):
        global _owner
        if _owner and preempt is None and _owner.preempt:
            _owner.preempt()
        if _owner:
            raise Busy('Another Blosm download is in progress')
        self.preempt = preempt
        _owner = self

    def release(self):
        global _owner
        if self is _owner:
            _owner = None


@contextmanager
def blocking():
    lease = Lease()
    try:
        yield
    finally:
        lease.release()
