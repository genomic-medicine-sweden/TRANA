#!/usr/bin/env python
"""Write the YAML that Eyrie reads a sample's results from."""

import argparse
from datetime import date
from pathlib import Path

import yaml

VERSION = "v0.1.0"


def results_section(directory, **result_files):
    """Return the part of the YAML for one output directory, or None if the run didn't produce any of its files.

    Each keyword argument is a key in the YAML with the path of its file, or None if there is no such file:

    >>> results_section("multiqc", report_file=Path("multiqc/multiqc_report.html"), data_file=None)
    {'enabled': True, 'directory': 'multiqc', 'report_file': 'multiqc_report.html'}
    """
    paths_in_directory = {}
    for yaml_key, result_file in result_files.items():
        if result_file:
            paths_in_directory[yaml_key] = str(result_file.relative_to(directory))

    if not paths_in_directory:
        return None
    return {"enabled": True, "directory": directory} | paths_in_directory


def nanoplot_section(directory, nanoplot_files):
    stats_file = next((path for path in nanoplot_files if path.name.endswith("NanoStats.txt")), None)
    section = results_section(directory, stats_file=stats_file)
    if section:
        section["html_files"] = sorted(path.name for path in nanoplot_files if path.suffix == ".html")
    return section


def sample_config(args):
    multiqc_data = args.multiqc_data / "multiqc_data.json" if args.multiqc_data else None
    config = {
        "sample": {
            "sample_id": args.sample_id,
            "sample_name": f"Sample_{args.sample_id}",
            "lims_id": f"LIMS_{args.sample_id}",
            "barcode": args.sample_id if args.sample_id.startswith("barcode") else None,
            "sequencing_run_id": f"RUN_{date.today():%Y_%m_%d}",
            "classification_type": "16S",
            "pipeline_software": "trana",
        },
        "analysis_output_dirpath": args.outdir,
        "results": results_section(
            "results", rel_abundance_file=args.rel_abundance, read_assignment_file=args.read_assignment
        ),
        "fastqc": results_section("fastqc", file=min(args.fastqc, default=None)),
        "krona": results_section("krona", file=args.krona),
        "multiqc": results_section(
            "multiqc",
            report_file=args.multiqc_report,
            data_file=multiqc_data if multiqc_data and multiqc_data.is_file() else None,
        ),
        "nanoplot": {
            stage: section
            for stage, section in (
                ("unprocessed", nanoplot_section("nanoplot_unprocessed", args.nanoplot_unprocessed)),
                ("processed", nanoplot_section("nanoplot_processed", args.nanoplot_processed)),
            )
            if section
        },
    }
    return {key: value for key, value in config.items() if value}


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, epilog="Give the files as <directory they are published to>/<file name>."
    )
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--outdir", required=True, help="Absolute path of the pipeline's output directory")
    parser.add_argument("--output", required=True, type=Path, help="YAML file to write")
    parser.add_argument("--rel-abundance", required=True, type=Path)
    parser.add_argument("--read-assignment", type=Path)
    parser.add_argument("--fastqc", nargs="+", type=Path, default=[], help="Eyrie shows one report: read 1 if paired")
    parser.add_argument("--krona", type=Path)
    parser.add_argument("--multiqc-report", type=Path)
    parser.add_argument("--multiqc-data", type=Path, help="MultiQC data directory")
    parser.add_argument("--nanoplot-unprocessed", nargs="+", type=Path, default=[])
    parser.add_argument("--nanoplot-processed", nargs="+", type=Path, default=[])
    parser.add_argument("--version", action="version", version=f"%(prog)s version {VERSION}")
    args = parser.parse_args()

    with open(args.output, "w") as output:
        yaml.safe_dump(sample_config(args), output, sort_keys=False)


if __name__ == "__main__":
    main()
