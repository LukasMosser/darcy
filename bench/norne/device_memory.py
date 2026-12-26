"""Sample whole-device used VRAM on workers allocated one exclusive GPU."""

import ctypes as ct
import threading
from contextlib import contextmanager


class Memory(ct.Structure):
    _fields_ = [(name, ct.c_ulonglong) for name in ("total", "free", "used")]


@contextmanager
def sample(period=0.05):
    stats = {"period_s": period, "samples": 0}
    stop = threading.Event()
    thread = None
    library = None

    def check(error):
        if error:
            raise RuntimeError(f"NVML error {error}")

    def read():
        check(library.nvmlDeviceGetMemoryInfo(device, ct.byref(info)))
        stats["samples"] += 1
        stats["peak_bytes"] = max(info.used, stats.get("peak_bytes", 0))

    def run():
        while not stop.wait(period):
            try:
                read()
            except RuntimeError as exc:
                stats["error"] = str(exc)
                break

    try:
        library = ct.CDLL("libnvidia-ml.so.1")
        device = ct.c_void_p()
        info = Memory()
        check(library.nvmlInit_v2())
        check(library.nvmlDeviceGetHandleByIndex_v2(0, ct.byref(device)))
        read()
        stats["baseline_bytes"] = info.used
        thread = threading.Thread(target=run, daemon=True)
        thread.start()
    except (OSError, RuntimeError, AttributeError) as exc:
        stats["error"] = str(exc)
    try:
        yield stats
    finally:
        stop.set()
        if thread is not None:
            thread.join()
        if library is not None:
            library.nvmlShutdown()
