"""The few parts of Ray that Dara uses, made with threads.

Ray opens network ports on every address of the computer and runs whatever code it is sent, and it takes many seconds to
start. Dara only needs it to use all processor cores, and its heavy work happens in BGMN, a separate program, so threads
do the same job without a network.
"""

import os
import pickle
import sys
import threading
import types
from concurrent.futures import FIRST_COMPLETED, Future
from concurrent.futures import wait as wait_for
from contextlib import contextmanager


class Cores:
    """Limits how many tasks run at once. A task gives its core back while it waits for other tasks, as in Ray."""

    def __init__(self, count: int):
        self.free = threading.Semaphore(count)
        self.held = threading.local()

    @contextmanager
    def use(self):
        with self.free:
            self.held.yes = True
            try:
                yield
            finally:
                self.held.yes = False

    @contextmanager
    def give_back(self):
        """Without this, tasks waiting for sub-tasks could hold every core and block forever."""
        held = getattr(self.held, "yes", False)
        if held:
            self.free.release()
        try:
            yield
        finally:
            if held:
                self.free.acquire()


class RemoteFunction:
    def __init__(self, function, cores: Cores):
        self.function, self.cores = function, cores

    def options(self, **_):
        return self

    def remote(self, *args, **kwargs) -> Future:
        """Start the function on copies of its arguments, as Ray does, so that tasks cannot change each other's data."""
        future = Future()
        sent = pickle.dumps((args, kwargs))

        def run():
            try:
                with self.cores.use():
                    args, kwargs = pickle.loads(sent)
                    result = pickle.loads(pickle.dumps(self.function(*args, **kwargs)))
            except BaseException as error:
                future.set_exception(error)
            else:
                future.set_result(result)

        threading.Thread(target=run, daemon=True).start()
        return future


def make_module(count: int | None = None) -> types.ModuleType:
    count = count or os.cpu_count() or 1
    cores = Cores(count)

    def remote(function=None, **_):
        return RemoteFunction(function, cores) if function else lambda f: RemoteFunction(f, cores)

    def get(futures):
        with cores.give_back():
            return futures.result() if isinstance(futures, Future) else [f.result() for f in futures]

    def wait(futures, timeout: float | None = None):
        with cores.give_back():
            done = wait_for(futures, timeout, FIRST_COMPLETED).done
        return [f for f in futures if f in done], [f for f in futures if f not in done]

    module = types.ModuleType("ray", __doc__)
    module.remote, module.get, module.wait, module.ObjectRef = remote, get, wait, Future
    module.is_initialized = lambda: True
    module.cluster_resources = lambda: {"CPU": count}
    return module


def replace_ray() -> None:
    """Call this before importing Dara."""
    sys.modules["ray"] = make_module()
