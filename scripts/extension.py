"""Post-evaluation orchestration. Only discriminating follow-ups are selected."""

from check_assessment import check
from helium_entropy import extensions, external
import bridge, check_continuations
import observation, extra_checks, sensitivity, noise, noise_retry, coordinates, certify_grid, verify_orders, calorimetry, recheck


def run():
    check()
    recheck.run()
    extensions.synthetic()
    external.issue()
    external.run()
    calorimetry.run()
    observation.run()
    extra_checks.run()
    noise.run()
    noise_retry.run()
    sensitivity.run()
    coordinates.run()
    certify_grid.run()
    verify_orders.run()
    bridge.run()
    check_continuations.run()


if __name__ == "__main__":
    run()
