"""CLI, mostly so the engine can be exercised without an MCP client.

    python -m editlint lint examples/demo_set.json
    python -m editlint lint examples/demo_set.json --policy therapeutic
    python -m editlint stage examples/demo_set.json
    python -m editlint explain PRX001
    python -m editlint resources
    python -m editlint checks
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import engine
from .registry import all_checks, get as get_check
from .render import (MAX_FINDINGS, render as render_report, render_check,
                     render_plan, render_resources)
from .resources import Registry


def _load(path: str) -> dict:
    text = Path(path).read_text(encoding="utf-8")
    if path.endswith((".yaml", ".yml")):
        try:
            import yaml
        except ImportError:
            raise SystemExit("PyYAML is not installed; use a .json edit set")
        return yaml.safe_load(text)
    return json.loads(text)


def _utf8_stdout() -> bool:
    """Windows consoles default to cp1252, which cannot encode the glyphs."""
    try:
        sys.stdout.reconfigure(encoding="utf-8")
        return True
    except Exception:
        enc = (getattr(sys.stdout, "encoding", "") or "").lower()
        return "utf" in enc


def main(argv: list[str] | None = None) -> int:
    unicode_ok = _utf8_stdout()
    p = argparse.ArgumentParser(prog="editlint")
    sub = p.add_subparsers(dest="cmd", required=True)

    for name in ("lint", "stage"):
        q = sub.add_parser(name)
        q.add_argument("path")
        q.add_argument("--policy")
        q.add_argument("--width", type=int, default=68)
        q.add_argument("--glyphs", choices=("unicode", "ascii"), default=None)
        q.add_argument("--json", action="store_true")
        q.add_argument("--no-low", action="store_true")
        q.add_argument("--max-findings", type=int, default=None, metavar="N",
                       help=f"cap findings shown (default {MAX_FINDINGS} for "
                            "the text report, no cap for --json; 0 removes "
                            "the cap entirely)")

    q = sub.add_parser("explain")
    q.add_argument("check")

    sub.add_parser("resources")
    sub.add_parser("checks")

    a = p.parse_args(argv)
    reg = Registry.load()

    if a.cmd == "resources":
        print(render_resources(reg))
        return 0

    if a.cmd == "checks":
        for c in all_checks():
            print(f"{c.id}  {c.scope.value:5s}  {c.title}")
        return 0

    if a.cmd == "explain":
        try:
            get_check(a.check)
        except KeyError as exc:
            print(exc, file=sys.stderr)
            return 2
        print(render_check(a.check))
        return 0

    try:
        es = engine.parse_edit_set(_load(a.path))
    except (engine.EditSetError, ValueError) as exc:
        print(f"edit set is not valid: {exc}", file=sys.stderr)
        return 2

    report, conflicts = engine.lint(es, reg, a.policy)
    plan = engine.stage(es, conflicts)

    if a.cmd == "stage":
        print(render_plan(plan) if not a.json
              else json.dumps(plan.to_dict(), indent=2))
        return 0

    # Unset means "cap the text report for readability, leave --json alone":
    # a redirect to a file is not a context window. An explicit 0 lifts both.
    cap = MAX_FINDINGS if a.max_findings is None else (a.max_findings or None)
    if a.json:
        print(json.dumps(report.to_dict(a.max_findings or None), indent=2))
    else:
        print(render_report(
            report, reg, width=a.width,
            glyphs=a.glyphs or ("unicode" if unicode_ok else "ascii"),
            show_low=not a.no_low,
            plan=plan if plan.n_stages > 1 else None,
            max_findings=cap,
        ))
    return 1 if report.blocking else 0


if __name__ == "__main__":
    raise SystemExit(main())
