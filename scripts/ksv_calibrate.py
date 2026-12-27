#!/usr/bin/env python3
"""Select a fixed KSV execution configuration from qualified full-MD trials.

This tool does not run MD, change chemical parameters, or tune during sampling.
The caller supplies paired full-engine measurements and numerical qualification.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import statistics

OPTIONS = {
    "BACKEND",
    "CERTIFICATE_SKIN",
    "CERTIFICATE_RADIUS",
    "CERTIFICATE_BLOCK_LENGTH",
}
ENVIRONMENT = {"PLUMED_NUM_THREADS", "OMP_WAIT_POLICY"}
ACTION = re.compile(
    r"^\s*(?:[^\s:]+:\s*)?VORONOI_(?:COORDINATION|DISTANCE|POSITION|ROLE)(?:\s|$)"
)


def positive(value):
    return type(value) in (int, float) and math.isfinite(value) and value > 0


def validate_options(options, environment):
    if not options or set(options) - OPTIONS:
        raise ValueError("Only exact execution options can be selected; kappa is fixed")
    if options.get("BACKEND") not in ("CPU", "CUDA"):
        raise ValueError("A measured selection must name CPU or CUDA explicitly")
    for key, value in options.items():
        if key != "BACKEND" and not positive(value):
            raise ValueError("Certificate lengths must be finite and positive")
    if set(environment) - ENVIRONMENT:
        raise ValueError("Unsupported environment override")
    threads = environment.get("PLUMED_NUM_THREADS", 1)
    if type(threads) is not int or threads < 1:
        raise ValueError("PLUMED_NUM_THREADS must be a positive integer")
    if environment.get("OMP_WAIT_POLICY", "PASSIVE") not in ("ACTIVE", "PASSIVE"):
        raise ValueError("OMP_WAIT_POLICY must be ACTIVE or PASSIVE")


def paired_times(trials, samples):
    ids = [trial["pair"] for trial in trials]
    if len(ids) < 3 or len(set(ids)) != len(ids):
        raise ValueError("At least three distinct paired trials are required")
    if samples is not None and set(ids) != samples:
        raise ValueError("Trial identifiers do not match the paired measurements")
    if not all(positive(trial["ms_per_step"]) for trial in trials):
        raise ValueError("Timings must be finite and positive")
    return {trial["pair"]: trial["ms_per_step"] for trial in trials}


def choose(document):
    """Require comparable trials and retain the baseline within measured noise."""
    if document.get("schema") != 1:
        raise ValueError("Unsupported measurement schema")
    identity = document["identity"]
    for field in (
        "chemical_signature",
        "hardware_signature",
        "runtime_signature",
        "input_sha256",
        "protocol",
    ):
        if not isinstance(identity.get(field), str) or not identity[field]:
            raise ValueError("Missing measurement identity: " + field)
    rows = {}
    seen = set()
    samples = None
    for candidate in document["candidates"]:
        name = candidate["name"]
        if name in seen:
            raise ValueError("Duplicate candidate name")
        seen.add(name)
        validate_options(candidate["options"], candidate.get("environment", {}))
        if candidate.get("identity") != identity:
            raise ValueError(
                "Candidates must share chemical, hardware and run identities"
            )
        validation = candidate["validation"]
        if validation.get("status") != "PASS":
            continue
        errors = [
            validation.get("max_abs_cv_error"),
            validation.get("max_abs_derivative_virial_error"),
        ]
        if any(
            type(x) not in (int, float) or not math.isfinite(x) or x < 0 for x in errors
        ):
            raise ValueError("Missing or non-finite qualification errors")
        if errors[0] > 1e-8 or errors[1] > 1e-7:
            continue
        by_pair = paired_times(candidate["trials"], samples)
        if samples is None:
            samples = set(by_pair)
        rows[name] = dict(
            candidate=candidate,
            by_pair=by_pair,
            median=statistics.median(by_pair.values()),
        )
    baseline = document["baseline"]
    if baseline not in rows:
        raise ValueError("The baseline must pass numerical qualification")
    fastest = min(rows, key=lambda name: (rows[name]["median"], name))
    ref, best = rows[baseline], rows[fastest]
    ratios = [ref["by_pair"][i] / best["by_pair"][i] for i in sorted(samples)]
    # A finite screen cannot establish a universal optimum. Demand improvement
    # in every paired trial and at least 5% median gain before changing baseline.
    eligible = []
    for name, row in rows.items():
        paired = [ref["by_pair"][i] / row["by_pair"][i] for i in sorted(samples)]
        if min(paired) > 1.0 and statistics.median(paired) >= 1.05:
            eligible.append(name)
    selected = (
        min(eligible, key=lambda name: (rows[name]["median"], name))
        if eligible
        else baseline
    )
    promote = selected != baseline
    result = dict(
        selected=selected,
        fastest_observed=fastest,
        paired_baseline_over_fastest=ratios,
        paired_baseline_over_selected=[
            ref["by_pair"][i] / rows[selected]["by_pair"][i] for i in sorted(samples)
        ],
        reason="consistent_paired_gain" if promote else "retain_within_noise",
        candidate=rows[selected]["candidate"],
        medians_ms_per_step={name: row["median"] for name, row in rows.items()},
    )
    # The engine-only run cannot win a CV calibration. Compare within
    # each pair before aggregating, since device speeds can vary by run.
    if "engine_control" in document:
        control = document["engine_control"]
        if control.get("identity") != identity:
            raise ValueError(
                "Engine control and trials must share a measurement identity"
            )
        engine = paired_times(control["trials"], samples)
        result["engine_control"] = {}
        for name, row in rows.items():
            timings = row["by_pair"]
            result["engine_control"][name] = dict(
                median_time_ratio=statistics.median(
                    timings[i] / engine[i] for i in samples
                ),
                median_extra_ms_per_step=statistics.median(
                    timings[i] - engine[i] for i in samples
                ),
            )
    return result


def render(text, options):
    """Preserve the chemical definition; require unambiguous single-line actions."""
    output, count = [], 0
    for line in text.splitlines():
        body, marker, comment = line.partition("#")
        if ACTION.match(body):
            if "..." in body or "KSV" not in body.split():
                raise ValueError("Use complete single-line KSV actions for calibration")
            for key in OPTIONS:
                body = re.sub(r"(?<!\S)" + key + r"=\S+", "", body)
            body = (
                body.rstrip()
                + " "
                + " ".join(
                    key + "=" + str(value) for key, value in sorted(options.items())
                )
            )
            count += 1
        output.append(body + ((" #" + comment) if marker else ""))
    if not count:
        raise ValueError("No KSV action found")
    return "\n".join(output) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path, required=True)
    parser.add_argument("--plumed", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    document = json.loads(args.measurements.read_text())
    original = args.plumed.read_bytes()
    if hashlib.sha256(original).hexdigest() != document["identity"]["input_sha256"]:
        raise ValueError("The PLUMED input does not match the measured chemical input")
    selection = choose(document)
    candidate = selection["candidate"]
    rendered = render(original.decode("utf-8"), candidate["options"])
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / "plumed.dat").write_text(rendered)
    environment = candidate.get("environment", {})
    (args.output / "environment.sh").write_text(
        "".join(
            "export " + key + "=" + str(value) + "\n"
            for key, value in sorted(environment.items())
        )
    )
    selection["identity"] = document["identity"]
    selection["measurements_sha256"] = hashlib.sha256(
        args.measurements.read_bytes()
    ).hexdigest()
    selection["scope"] = (
        "Fixed preflight choice, not live adaptation or chemical validation"
    )
    (args.output / "selection.json").write_text(json.dumps(selection, indent=2) + "\n")
    print(
        json.dumps(
            {
                key: selection[key]
                for key in ("selected", "reason", "medians_ms_per_step")
            }
        )
    )


if __name__ == "__main__":
    main()
