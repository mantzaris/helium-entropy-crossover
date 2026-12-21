import os, sys
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here / "src"), str(here.parent)]
from common import dispatch
from baseline import audit, fixtures as basic_fixtures


def fixtures(out):
    from engine import fixtures2

    return basic_fixtures(out) + fixtures2(out)


if __name__ == "__main__":
    if "--no-external" in sys.argv:
        # Keep a partial viewer run separate from the full evidence and caches.
        root = Path(os.environ.get("HELIUM2_OUT", here.parents[1] / "runs/plan2"))
        os.environ["HELIUM2_OUT"] = str(root / "viewer_only")
    if sys.argv[1] in ("fixtures", "audit", "freeze"):
        dispatch(here.name, audit, fixtures, [], None)
    else:
        from program import steps, verify, forecast

        dispatch(here.name, audit, fixtures, steps, verify, forecast)
