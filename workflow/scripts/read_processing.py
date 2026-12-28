"""Summarize the input chosen by the sample worker."""


def summary(processing):
    reads = processing.get("read_processing", {}).get("assembly", {})
    return {"read_acquisition_method": reads.get("method", "unknown"),
            "fastp_applied": "no"}
