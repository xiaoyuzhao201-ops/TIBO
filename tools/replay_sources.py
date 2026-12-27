"""Re-extract published inputs in an isolated copy and compare bytes. Offline, no writes to data/."""
import argparse
from hashlib import sha256
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def checks(raw, mu, pdf):
    py = sys.executable
    trees, tables, names = (raw / k for k in ("Trees.zip", "Figures_tables_files.zip", "wcvp.zip"))
    chen = [raw / "chen.pdf", raw / "chen.xlsx"]
    # Interpreter, extractor, arguments, stdout target (if any), other outputs relative to data/.
    yield py, "extract_paftol", [trees], "paftol.json", []
    yield py, "extract_times", [trees], "calibrations.json", []
    yield py, "extract_families", [trees, tables], "paftol_families.json", []
    yield py, "extract_pa_genera", [tables], "paftol_genera.tsv", []
    yield py, "extract_names", [names], "species_names.json", []
    yield py, "extract_samples", [trees, tables, names], "paftol_samples.json", []
    yield py, "extract_chen", [raw / "chron.tar.gz", raw / "names"], "chen.json", []
    yield pdf, "extract_apgv", [raw / "apgv.pdf"], "taxonomy/apgv.tsv", []
    yield pdf, "trace_apgv", [raw / "apgv.pdf"], "taxonomy/apgv.nwk", []
    yield mu, "extract_zh", [raw / "liu.pdf"], "zh_names.tsv", []

    def topology(study, directory="genetic"):
        return [directory + "/" + study + suffix + ".tsv.gz" for suffix in ("", "_samples")]

    yield py, "extract_global", [trees, tables], None, topology("nuclear")
    yield py, "extract_global_times", [raw], "genetic/nuclear_ages.tsv.gz", []
    yield py, "extract_ena", [raw / "ena", "--output", "data/registry"], None, ["registry/ena.tsv","registry/source.json"]
    yield py, "extract_chronotree", [raw, "data/dates"], None, ["dates/tree.tsv.gz", "dates/material.tsv.gz"]
    yield py, "extract_fossils", [raw, "data/fossils"], None, ["fossils/calibrations.tsv", "fossils/source.json"]
    yield py, "extract_kew4", [raw / "kew", "data/kew4"], None, topology("kew4", "kew4") + ["kew4/manifest.json"]
    yield py, "extract_onekp", [raw / k for k in ("main.tree", "fig.tre", "table.xlsx")], None, topology("onekp")
    yield mu, "extract_plastid", [raw / "li5_ESM.pdf", raw / "li1_ESM.xlsx", "data/genetic"], None, topology("plastid")
    yield mu, "extract_chen_species", chen + [raw / "names"], None, topology("chen")
    yield mu, "habitat_chen", chen, None, ["habitat/" + k + ".tsv" for k in ("chen", "kew4", "zuntini")]
    yield py, "habitat_extra", [names], None, ["ecology-extra/wcvp.tsv"]
    yield py, "extract_wcvp", [names], None, ["taxonomy/wcvp_" + k for k in ("names.tsv.gz", "genera.tsv.gz", "summary.json")]
    yield py, "extract_wcvp", [names, "--expanded"], None, [
        "reference/additional.tsv.gz", "reference/lookup.json", "reference/species.tsv.gz"]
    yield py, "extract_lexicon", [names], None, ["lexicon/manifest.json"] + [
        f"lexicon/usage-{i}.tsv.gz" for i in range(1, 4)]
    yield py, "report_conflicts", [], "taxonomy_conflicts.tsv", []
    yield py, "report_expanded", ["--originals", raw / "kew"], "reference/conflicts4.tsv", []
    yield py, "audit_genetic_labels", [], "reference/genetic_review.tsv", []


def run(args):
    matched, failed = 0, []
    with tempfile.TemporaryDirectory(prefix="tibo-replay-") as tmp:
        tmp = Path(tmp)
        for name in ("tools", "tibo", "data"):
            shutil.copytree(ROOT / name, tmp / name, ignore=shutil.ignore_patterns("__pycache__"))
        for exe, tool, argv, stdout, files in checks(args.raw.absolute(), args.mu_python, args.pdf_python):
            if args.only and tool not in args.only:
                continue
            if tool == "report_conflicts":
                subprocess.run([sys.executable, "-B", "-c",
                                "from tibo.systematics.output import publish_classification; publish_classification()"],
                               cwd=tmp, check=True)
            outputs = files + ([stdout] if stdout else [])
            for f in outputs:
                (tmp / "data" / f).unlink()
            cmd = [exe, "-B", f"tools/{tool}.py", *argv]
            result = subprocess.run(cmd, cwd=tmp, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if stdout and not result.returncode:
                (tmp / "data" / stdout).write_bytes(result.stdout)
            bad = []
            for f in outputs:
                actual = tmp / "data" / f
                expected = ROOT / "data" / f
                if not actual.exists() or sha256(actual.read_bytes()).digest() != sha256(expected.read_bytes()).digest():
                    bad.append(f)
                    # Keep later, independent checks usable after a mismatch.
                    shutil.copyfile(expected, actual)
            if result.returncode or bad:
                failed.append((tool, bad))
                print("FAIL", tool, bad, result.stderr.decode(errors="replace")[-1200:], flush=True)
            else:
                print("OK", tool, *outputs, flush=True)
                matched += len(outputs)
    if failed or not matched:
        raise SystemExit(f"{matched} matched, failures or empty selection: {failed}")
    print(f"{matched} output files identical to data/ (including compressed bytes)")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path, help="input directory as listed in DATA_SOURCES.md")
    p.add_argument("--mu-python", default=sys.executable, help="interpreter with PyMuPDF")
    p.add_argument("--pdf-python", default=sys.executable, help="interpreter with pdfplumber, pypdf and Pillow")
    p.add_argument("--only", nargs="+", help="optional extractor names without extension",
                   choices=sorted({r[1] for r in checks(Path("."), "", "")}))
    run(p.parse_args())
