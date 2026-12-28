"""The few parts of Ray that Dara uses, made with Python's own processes and threads.

Ray opens network ports on every address of the computer and runs whatever code it is sent. Dara only needs it to use all
processor cores, which a pool of processes does without a network.
"""

import importlib
import multiprocessing
import os
import pickle
import sys
import threading
import types
from concurrent.futures import FIRST_COMPLETED, Future, ProcessPoolExecutor
from concurrent.futures import wait as wait_for

# Tasks that mostly wait for other tasks. In the pool they could take every process and block forever.
WAITING_TASKS = ("_remote_expand_node",)


def _prepare_process(setup) -> None:
    """Runs first in every process of the pool."""

    def stop_with_parent():
        multiprocessing.parent_process().join()
        os._exit(1)

    threading.Thread(target=stop_with_parent, daemon=True).start()
    replace_ray(setup)
    if setup:
        setup()


def _run(module: str, name: str, arguments: bytes):
    function = getattr(importlib.import_module(module), name)
    function = getattr(function, "function", function)  # what @ray.remote wrapped
    args, kwargs = pickle.loads(arguments)
    return function(*args, **kwargs)


class RemoteFunction:
    """Runs the function on copies of its arguments, as Ray does, so that tasks cannot change each other's data."""

    def __init__(self, function, submit, in_thread: bool):
        self.function, self.submit, self.in_thread = function, submit, in_thread

    def options(self, **_):
        return self

    def remote(self, *args, **kwargs) -> Future:
        arguments = pickle.dumps((args, kwargs))
        if not self.in_thread:
            return self.submit(_run, self.function.__module__, self.function.__name__, arguments)
        future = Future()

        def run():
            try:
                args, kwargs = pickle.loads(arguments)
                result = pickle.loads(pickle.dumps(self.function(*args, **kwargs)))
            except BaseException as error:
                future.set_exception(error)
            else:
                future.set_result(result)

        threading.Thread(target=run, daemon=True).start()
        return future


def make_module(setup=None, count: int | None = None, waiting_tasks=WAITING_TASKS) -> types.ModuleType:
    """`setup` is a function that every process of the pool calls first."""
    count = count or os.cpu_count() or 1
    if sys.platform == "win32":
        count = min(count, 61)  # the most a pool can have there
    pool, lock = None, threading.Lock()

    def submit(*task) -> Future:
        nonlocal pool
        with lock:
            if pool is None:
                # "spawn" starts clean processes. Copying this one while it runs threads is not safe.
                context = multiprocessing.get_context("spawn")
                pool = ProcessPoolExecutor(count, context, _prepare_process, (setup,))
        return pool.submit(*task)

    def remote(function=None, **_):
        def wrap(f):
            return RemoteFunction(f, submit, f.__name__ in waiting_tasks)

        return wrap(function) if function else wrap

    def get(futures):
        return futures.result() if isinstance(futures, Future) else [f.result() for f in futures]

    def wait(futures, timeout: float | None = None):
        done = wait_for(futures, timeout, FIRST_COMPLETED).done
        return [f for f in futures if f in done], [f for f in futures if f not in done]

    module = types.ModuleType("ray", __doc__)
    module.remote, module.get, module.wait, module.ObjectRef = remote, get, wait, Future
    module.is_initialized = lambda: True
    module.cluster_resources = lambda: {"CPU": count}
    return module


def replace_ray(setup=None) -> None:
    """Call this before importing Dara."""
    sys.modules["ray"] = make_module(setup)
