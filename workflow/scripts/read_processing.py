"""Summarize the input chosen by the sample worker."""

EM_FIELDS = ("em_iterations", "em_limit_warning")


def em_summary(processing):
    quant = (processing or {}).get("read_processing", {}).get("quant", {})
    return {key: quant.get(key, "") for key in EM_FIELDS}


def summary(processing):
    reads = processing.get("read_processing", {}).get("assembly", {})
    return {"read_acquisition_method": reads.get("method", "unknown"),
            "fastp_applied": "no", **em_summary(processing)}
