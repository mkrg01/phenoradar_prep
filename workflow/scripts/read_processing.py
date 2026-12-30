"""Summarize the input chosen by the sample worker."""

EM_FIELDS = ("em_iterations", "em_limit_warning")
INPUT_FIELDS = ("read_source", "read_format", "read_fallback_reason", "read_checksums",
                "input_records", "input_bases")


def em_summary(processing):
    quant = (processing or {}).get("read_processing", {}).get("quant", {})
    return {key: quant.get(key, "") for key in EM_FIELDS}


def input_summary(processing):
    reads = (processing or {}).get("read_processing", {}).get("assembly", {})
    return {"read_acquisition_method": reads.get("method", "unknown"),
            "read_source": reads.get("source", "unknown"),
            "read_format": reads.get("format", "unknown"),
            "read_fallback_reason": reads.get("fallback_reason", "unknown"),
            "read_checksums": ",".join(reads.get("checksums", [])),
            "input_records": reads.get("records", ""), "input_bases": reads.get("bases", "")}


def check_read_inputs(previous, current):
    """Partial retries must not pair a Full assembly with Lite TPM, or vice versa."""
    left = (previous or {}).get("read_processing", {}).get("assembly", {})
    right = (current or {}).get("read_processing", {}).get("assembly", {})
    for field in ("source", "format", "checksums", "records", "bases"):
        if field in left and field in right and left[field] != right[field]:
            raise ValueError(f"assembly and quantification used different read {field}, rebuild the sample")


def summary(processing):
    return {**input_summary(processing), "fastp_applied": "no", **em_summary(processing)}
