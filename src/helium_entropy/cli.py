"""Audited stage entry point. Run from the repository root."""

import argparse, tomllib, subprocess, time, os
from . import sources as s
from . import protocol as p
from pathlib import Path
from .sources import RES
import json

STAGES = {
    "S01": ("E0", 201, 1),
    "S02": ("E1", 5160, 3),
    "S03": ("E2,E3", 516, 3),
    "S04": ("E4", 36, 3),
    "S05": ("E5,E6,E7", 860, 2),
    "S08": ("E2,E3,E4,E5,E6,E7,E8", 2400, 5),
}


def main():
    q = argparse.ArgumentParser(description=__doc__)
    q.add_argument("action", choices=["audit", "run", "lock", "evaluate", "report"])
    for a in ["stage", "config", "lock", "out", "experiments"]:
        q.add_argument("--" + a)
    for a in ["dry-run", "resume", "verify", "partial"]:
        q.add_argument("--" + a, action="store_true")
    a = q.parse_args()
    cfg = tomllib.loads(Path(a.config).read_text()) if a.config else {}
    if a.action == "run":
        if a.stage not in STAGES:
            q.error("specify S01 to S05 or S08")
        e, n, f = STAGES[a.stage]
        if a.experiments and set(e.split(",")) != set(a.experiments.split(",")):
            q.error("use full stage experiment list")
        if cfg.get("split") == "reserved":
            q.error("reserved access only through evaluate")
        if a.config and cfg != tomllib.loads(
            Path("configs/" + cfg["split"] + ".toml").read_text()
        ):
            q.error("unsupported configuration variant")
    else:
        n, f = {
            "evaluate": (1290, 3),
            "audit": (0, 0),
            "lock": (0, 0),
            "report": (0, 25),
        }[a.action]
    if a.action == "lock" and cfg != tomllib.loads(
        Path("configs/reserved.toml").read_text()
    ):
        q.error("reserved.toml required")
    if a.action in ("evaluate", "report") and not a.partial:
        if not a.lock:
            q.error("specify --lock")
        p.verify(a.lock)
    if a.dry_run:
        print(
            dict(
                stage=a.stage or a.action,
                split="reserved"
                if a.action == "evaluate"
                else cfg.get("split", "offline"),
                minimum_tasks=n,
                figures_in_report=f,
                storage_budget_GiB=4 if n > 300 else 1,
                requires="dependency lock, local source and solver for fits, frozen forecasts for assessment",
            )
        )
        return
    Path("runs").mkdir(exist_ok=True)
    if a.action == "audit":
        s.audit()
        s.manifest()
    elif a.action == "lock":
        p.lock(a.out or "runs/locked_protocol.json")
    elif a.action == "evaluate":
        if a.partial:
            q.error("no partial evaluation")
        if (RES / "decisions.csv").exists() and not a.resume:
            q.error("previous evaluation exists")
        p.evaluate(a.lock)
    elif a.action == "report":
        if a.partial and not (RES / "decisions.csv").exists():
            print(
                "Partial evidence only. See results and docs/status.md. No primary verdict."
            )
            return
        if not a.partial:
            p.verify(a.lock)
        subprocess.run(["python", "scripts/figures.py"], check=True)
        subprocess.run(["python", "scripts/build_report.py"], check=True)
    else:
        from . import (
            replay,
            mechanisms,
            rankings,
            inverse,
            pilot,
            batch,
            comparison,
            controls,
        )

        if a.stage == "S01":
            replay.run()
        if a.stage == "S02":
            mechanisms.reference()
        if a.stage == "S03":
            rankings.run()
            inverse.run()
        if a.stage == "S04":
            if cfg.get("split") == "pilot":
                pilot.run()
                pilot.run(True)
            else:
                comparison.physics_models()
                batch.launch(batch.MAIN + batch.CTR, "reference")
        if a.stage == "S05":
            batch.launch(batch.ALT, "alternatives")
            comparison.transfer("development")
            s.write(
                RES / "graph.csv", sum([comparison.graph(w) for w in [2, 4, 16]], [])
            )
            comparison.bank()
            controls.analysis()
            controls.projection()
        if a.stage == "S08":
            if not (RES / "decisions.csv").exists():
                q.error("assessment required")
            subprocess.run(["python", "scripts/extension.py"], check=True)


if __name__ == "__main__":
    main()
