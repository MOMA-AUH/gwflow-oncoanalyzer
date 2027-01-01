"""Extend the arguments of a full GRCh38 paired workflow."""

from gwflow_oncoanalyzer import DnaReportingReference


def with_dna_reporting(arguments, misc, gridss_index, images=None, primary_tumor_location=None):
    budgets = {
        "peach": (1, "8g", "02:00:00"),
        "lilac": (6, "40g", "12:00:00"),
        "virusbreakend": (12, "96g", "24:00:00"),
        "virusinterpreter": (2, "8g", "02:00:00"),
    }
    return {
        **arguments,
        "dna_reporting": DnaReportingReference(misc, gridss_index),
        "primary_tumor_location": primary_tumor_location,
        "images": {**(arguments.get("images") or {}), **(images or {})},
        "resources": {**arguments["resources"], **{
            tool: dict(cores=cores, memory=memory, walltime=walltime)
            for tool, (cores, memory, walltime) in budgets.items()
        }},
    }
