#!/usr/bin/env python3
"""List, for each tool task, the inputs that pipelines and subworkflows actually set.

Walks every `call` in definitions/*.wdl and definitions/subworkflows/*.wdl (and calls to
tool tasks made from tool-level `workflow wf` wrappers), and records, per tool task:

  - which inputs are set at the call site, with the expression text (and a literal
    value when the expression is a constant), and which caller set them;
  - which optional inputs are never set by anyone (so tests leave them at defaults).

Output: tests/tools/call_options.json (or the path given as the first argument).

Usage:
    tmp/conda_miniwdl/bin/python tests/scripts/extract_call_options.py [out.json]
"""
import glob
import json
import os
import sys

import WDL

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFS = os.path.join(REPO, "definitions")
TOOLS = os.path.join(DEFS, "tools")


def literal(expr):
    """Return a JSON-able value when expr is a constant, else None."""
    if isinstance(expr, (WDL.Expr.Boolean, WDL.Expr.Int, WDL.Expr.Float)):
        return expr.value
    if isinstance(expr, WDL.Expr.String) and all(isinstance(p, str) for p in expr.parts):
        return "".join(expr.parts[1:-1]) if len(expr.parts) >= 2 else ""
    if isinstance(expr, WDL.Expr.Array) and all(literal(i) is not None for i in expr.items):
        return [literal(i) for i in expr.items]
    return None


def task_signature(task):
    sig = {}
    for decl in (task.inputs or []) if isinstance(task, WDL.Tree.Task) else (task.available_inputs and [b.value for b in task.available_inputs if "." not in b.name] or []):
        sig[decl.name] = {
            "type": str(decl.type),
            "optional": decl.type.optional,
            "has_default": decl.expr is not None,
            "default": str(decl.expr) if decl.expr is not None else None,
        }
    return sig


def walk_calls(body):
    for node in body:
        if isinstance(node, WDL.Tree.Call):
            yield node
        elif isinstance(node, (WDL.Tree.Scatter, WDL.Tree.Conditional)):
            yield from walk_calls(node.body)


def main():
    out_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "tests", "tools", "call_options.json")
    result = {}
    # Signatures of every tool task.
    for path in sorted(glob.glob(os.path.join(TOOLS, "*.wdl"))):
        tool = os.path.basename(path)[:-4]
        doc = WDL.load(path)
        for task in doc.tasks:
            result.setdefault(tool, {})[task.name] = {
                "inputs": task_signature(task),
                "docker": str(task.runtime.get("docker")) if task.runtime.get("docker") else None,
                "callers": [],
                "set_inputs": {},
            }

    callers = sorted(glob.glob(os.path.join(DEFS, "*.wdl")) + glob.glob(os.path.join(DEFS, "subworkflows", "*.wdl"))
                     + glob.glob(os.path.join(TOOLS, "*.wdl")))
    for path in callers:
        try:
            doc = WDL.load(path)
        except Exception as exc:  # pragma: no cover
            print(f"WARNING: failed to load {path}: {exc}", file=sys.stderr)
            continue
        if doc.workflow is None:
            continue
        rel = os.path.relpath(path, DEFS)
        for call in walk_calls(doc.workflow.body):
            callee = call.callee
            if not isinstance(callee, (WDL.Tree.Task, WDL.Tree.Workflow)):
                continue
            src = os.path.abspath(callee.pos.uri if os.path.isabs(callee.pos.uri) else os.path.join(os.path.dirname(path), callee.pos.uri))
            src = os.path.abspath(callee.pos.abspath) if getattr(callee.pos, "abspath", None) else src
            if os.path.dirname(src) != TOOLS:
                continue
            tool = os.path.basename(src)[:-4]
            key = callee.name if isinstance(callee, WDL.Tree.Task) else "workflow:" + callee.name
            entry = result.setdefault(tool, {}).setdefault(key, {"inputs": task_signature(callee), "callers": [], "set_inputs": {}})
            site = f"{rel}:{call.pos.line} ({call.name})"
            if rel.startswith("tools/"):
                site = "wrapper " + site
            entry["callers"].append(site)
            for name, expr in (call.inputs or {}).items():
                rec = entry["set_inputs"].setdefault(name, {"values": [], "exprs": [], "sites": []})
                lit = literal(expr)
                if lit is not None and lit not in rec["values"]:
                    rec["values"].append(lit)
                # A bare reference to a caller input with a constant default: record that default.
                ident = expr.expr if isinstance(expr, WDL.Expr.Get) and isinstance(expr.expr, WDL.Expr.Ident) and expr.member is None else None
                if lit is None and ident is not None and "." not in ident.name:
                    for decl in doc.workflow.inputs or []:
                        if decl.name == ident.name and decl.expr is not None:
                            dlit = literal(decl.expr)
                            if dlit is not None and dlit not in rec.setdefault("caller_defaults", []):
                                rec["caller_defaults"].append(dlit)
                text = str(expr)
                if text not in rec["exprs"]:
                    rec["exprs"].append(text)
                rec["sites"].append(site)

    for tool, tasks in result.items():
        for tname, entry in tasks.items():
            sig = entry.get("inputs", {})
            entry["optional_never_set"] = sorted(
                n for n, d in sig.items() if (d["optional"] or d["has_default"]) and n not in entry["set_inputs"]
            )
            entry["optional_set"] = sorted(
                n for n, d in sig.items() if (d["optional"] or d["has_default"]) and n in entry["set_inputs"]
            )
            entry["referenced"] = any(not c.startswith("wrapper ") for c in entry["callers"])
    # A task called only from its own tool-level workflow counts as referenced when a
    # pipeline calls that workflow.
    for tool, tasks in result.items():
        if any(k.startswith("workflow:") and e["referenced"] for k, e in tasks.items()):
            for e in tasks.values():
                e["referenced"] = True

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as fh:
        json.dump(result, fh, indent=1, sort_keys=True)
    n_tasks = sum(len(t) for t in result.values())
    unref = sorted(f"{tool}.{t}" for tool, ts in result.items() for t, e in ts.items() if not e["referenced"])
    print(f"wrote {out_path}: {len(result)} tools, {n_tasks} tasks; unreferenced: {', '.join(unref)}")


if __name__ == "__main__":
    main()
