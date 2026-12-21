import sys
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here / "src"), str(here.parent)]
from common import dispatch
from inverse_baseline import audit, fixtures

if __name__ == "__main__":
    if sys.argv[1] in ("fixtures", "audit", "freeze"):
        dispatch(here.name, audit, fixtures, [], None)
    else:
        from program import steps, verify, forecast

        dispatch(here.name, audit, fixtures, steps, verify, forecast)
