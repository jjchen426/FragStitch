"""Observe selected GPU capacities for reproducible initial batch selection."""

import csv
from decimal import Decimal, InvalidOperation
import subprocess


HIGH_MEMORY_THRESHOLD_BYTES = 40_000_000_000


def detect_selected_gpu_memory(gpus):
    """Use the smallest selected capacity; an unknown selected device keeps the heuristic."""
    devices = [{"requested": str(gpu), "index": None, "uuid": None, "total_bytes": None}
               for gpu in gpus]
    report = {"devices": devices, "minimum_total_bytes": None,
              "threshold_bytes": HIGH_MEMORY_THRESHOLD_BYTES,
              "initial_batch_policy": "length_heuristic"}
    try:
        result = subprocess.run(
            ["nvidia-smi", "--query-gpu=index,uuid,memory.total", "--format=csv,noheader,nounits"],
            capture_output=True, text=True, timeout=5, check=True,
        )
    except (OSError, subprocess.SubprocessError) as error:
        report["query_error"] = str(error)
        return report
    observed = []
    for row in csv.reader(result.stdout.splitlines()):
        if len(row) != 3:
            continue
        index, uuid, capacity = (value.strip() for value in row)
        try:
            index = int(index)
        except ValueError:
            continue
        if index < 0 or not uuid:
            continue
        try:
            memory = Decimal(capacity)
            total_bytes = int(memory * (1024 ** 2)) if memory.is_finite() and memory > 0 else None
        except (InvalidOperation, ValueError, OverflowError):
            total_bytes = None
        observed.append({"index": index, "uuid": uuid, "total_bytes": total_bytes})
    for device in devices:
        requested = device["requested"]
        if requested.isdecimal():
            matches = [row for row in observed if row["index"] == int(requested)]
        else:
            matches = [row for row in observed if row["uuid"] == requested]
            if not matches and requested.startswith("GPU-"):
                matches = [row for row in observed if row["uuid"].startswith(requested)]
        if len(matches) == 1:
            device.update(matches[0])
    if devices and all(device["total_bytes"] is not None for device in devices):
        report["minimum_total_bytes"] = min(device["total_bytes"] for device in devices)
        if report["minimum_total_bytes"] >= HIGH_MEMORY_THRESHOLD_BYTES:
            report["initial_batch_policy"] = "default_100"
    return report
