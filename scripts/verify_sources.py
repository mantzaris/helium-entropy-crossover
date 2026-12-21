"""Verify retrieved files by identity and digest without changing the manifest."""

from helium_entropy.sources import VIEW, AUDIT, UP, PUBLIC, sha
import pandas as pd


def verify():
    sources = {
        p.name: p
        for p in (
            VIEW,
            AUDIT / "check_helium.py",
            AUDIT / "comparison.csv",
            UP / "provenance/release_sha256.json",
            UP / "brooks_donnelly_reference/reference.csv",
        )
    }
    for f in PUBLIC.rglob("*"):
        if f.is_file():
            if f.name in sources:
                raise ValueError("duplicate source locator " + f.name)
            sources[f.name] = f
    manifest = pd.read_csv("data/manifest.csv")
    for row in manifest.itertuples():
        if row.locator not in sources or sha(sources[row.locator]) != row.sha256:
            raise ValueError("Missing or changed source " + row.locator)
    print("Verified", len(manifest), "source checksums")


if __name__ == "__main__":
    verify()
