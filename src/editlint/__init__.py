"""editlint — a deterministic pre-flight check for multiplex edit sets.

The premise: the hard part of multiplex editing is not scoring guides one at a
time, which existing tools do well. It is the interactions — break pairs,
shared off-targets, construct recombination, combinatorial growth — which are
properties of the SET and are invisible to per-guide tools.

Those interactions are arithmetic: distances between coordinates, Hamming
distances between strings, counts of pairs, graph colouring. No model needs to
be trained. What the arithmetic cannot do is decide what matters for a given
experiment, and that is the part a language model is actually good at.

So: this package computes and renders; the agent reads and reasons. Every
number is tagged with where it came from, and every check that could not run
says so out loud.
"""

from .engine import EditSetError, lint, parse_edit_set, stage
from .model import EditSet, Finding, Guide, LintReport, OffTarget, Site, Tier
from .policy import POLICIES
from .registry import all_checks, get as get_check
from .render import render, render_check, render_plan, render_resources
from .resources import Registry

__version__ = "0.1.0"

__all__ = [
    "EditSet", "EditSetError", "Finding", "Guide", "LintReport", "OffTarget",
    "POLICIES", "Registry", "Site", "Tier", "all_checks", "get_check", "lint",
    "parse_edit_set", "render", "render_check", "render_plan",
    "render_resources", "stage", "__version__",
]
