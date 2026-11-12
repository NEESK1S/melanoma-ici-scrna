"""Download official GEO SOFT metadata for discovery, Hugo and Riaz."""
from importlib import import_module
from common import load_config


def main():
    cfg = load_config()
    fetch = import_module("00_download").fetch
    for name in ["sade_feldman", "hugo", "riaz"]:
        cohort = cfg["cohorts"][name]
        acc = cohort["accession"]
        url = cohort["suppl_url"].removesuffix("suppl/") + f"soft/{acc}_family.soft.gz"
        fetch(url, cfg["paths"]["raw"] / name / f"{acc}_family.soft.gz")


if __name__ == "__main__":
    main()
