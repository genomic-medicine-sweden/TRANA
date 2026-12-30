#!/usr/bin/env python
"""Write the YAML that Eyrie reads a sample's results from."""

import argparse
from datetime import date
from pathlib import Path

import yaml

VERSION = "v0.1.0"


def read_software_versions(versions_files):
    """Return the version of each tool from versions files, which list the tools by the process that ran them."""
    software_versions = {}
    for versions_file in versions_files:
        # BaseLoader reads versions as text, as 1.30 would otherwise become the number 1.3
        for process_versions in yaml.load(versions_file.read_text(), Loader=yaml.BaseLoader).values():
            software_versions.update(process_versions)
    return {software: version.removeprefix("v") for software, version in software_versions.items()}


def results_section(directory, software, software_version, **result_files):
    """Return the part of the YAML for one output directory, or None if the run didn't produce any of its files.

    Each other keyword argument is a key in the YAML with the path of its file, or None if there is no such file:

    >>> results_section("krona", "krona", "2.8.1", file=Path("krona/a.html"), other_file=None)
    {'enabled': True, 'directory': 'krona', 'software': 'krona', 'software_version': '2.8.1', 'file': 'a.html'}
    """
    paths_in_directory = {}
    for yaml_key, result_file in result_files.items():
        if result_file:
            paths_in_directory[yaml_key] = str(result_file.relative_to(directory))

    if not paths_in_directory:
        return None
    return {
        "enabled": True,
        "directory": directory,
        "software": software,
        "software_version": software_version,
    } | paths_in_directory


def nanoplot_section(directory, nanoplot_version, nanoplot_files):
    stats_file = next((path for path in nanoplot_files if path.name.endswith("NanoStats.txt")), None)
    section = results_section(directory, "nanoplot", nanoplot_version, stats_file=stats_file)
    if section:
        section["html_files"] = sorted(path.name for path in nanoplot_files if path.suffix == ".html")
    return section


def sample_config(args):
    versions = read_software_versions(args.versions)
    multiqc_data = args.multiqc_data / "multiqc_data.json" if args.multiqc_data else None
    nanoplot_version = versions.get("nanoplot")
    config = {
        "sample": {
            "sample_id": args.sample_id,
            "sample_name": f"Sample_{args.sample_id}",
            "lims_id": f"LIMS_{args.sample_id}",
            "barcode": args.sample_id if args.sample_id.startswith("barcode") else None,
            "sequencing_run_id": f"RUN_{date.today():%Y_%m_%d}",
            "classification_type": "16S",
            "pipeline_software": "trana",
            "pipeline_version": args.pipeline_version,
        },
        "analysis_output_dirpath": args.outdir,
        "results": results_section(
            "results",
            "emu",
            versions.get("emu"),
            rel_abundance_file=args.rel_abundance,
            read_assignment_file=args.read_assignment,
        ),
        "fastqc": results_section("fastqc", "fastqc", versions.get("fastqc"), file=min(args.fastqc, default=None)),
        "krona": results_section("krona", "krona", versions.get("krona"), file=args.krona),
        "multiqc": results_section(
            "multiqc",
            "multiqc",
            versions.get("multiqc"),
            report_file=args.multiqc_report,
            data_file=multiqc_data if multiqc_data and multiqc_data.is_file() else None,
        ),
        "nanoplot": {
            stage: section
            for stage, section in (
                ("unprocessed", nanoplot_section("nanoplot_unprocessed", nanoplot_version, args.nanoplot_unprocessed)),
                ("processed", nanoplot_section("nanoplot_processed", nanoplot_version, args.nanoplot_processed)),
            )
            if section
        },
        "database_info": [
            {"software": software, "name": name, "version": version} for software, name, version in args.database
        ],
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
    parser.add_argument("--pipeline-version", help="Version of TRANA")
    parser.add_argument("--versions", nargs="+", type=Path, default=[], help="YAML files with the tool versions")
    parser.add_argument(
        "--database",
        nargs=3,
        action="append",
        default=[],
        metavar=("SOFTWARE", "NAME", "VERSION"),
        help="Database used by a tool, can be given several times",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s version {VERSION}")
    args = parser.parse_args()

    with open(args.output, "w") as output:
        yaml.safe_dump(sample_config(args), output, sort_keys=False)


if __name__ == "__main__":
    main()
