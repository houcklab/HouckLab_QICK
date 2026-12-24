"""Bench measurement of the drive chain in a cable loop: no refrigerator, no qubit."""

from qicklab.experiments.line_response import LineResponse
from qicklab.runs.bench import _run


def run_line_response(ctx, line_params):
    """docs/experiments/line_response.md"""
    return _run(LineResponse, "LineResponse", ctx, line_params)
