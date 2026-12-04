"""
test_audit_tools.py

The two stage 4 audits (tools/audit_stage4_calls.py, tools/audit_stage4_rules.py) on the tutorial example (example_data/workdir, seven
A. thaliana genes). Expected outcomes, written before running:
  1. run_pipeline.sh steps 2-9 with the published preset (presets/method_options_brassicaceae_20261202.json, IQ-TREE
     ancestors) on a copy of the example reproduces example_data/expected (the tutorial's own check);
  2. both audits on that run: VERDICT CLEAN, exit 0, "1 of 1 species audited";
  3. negative control, calls audit: one ORF_Node changed in the step 7 table (stage4_rules .../athaliana_nodes_summary_filtered.tsv)
     -> VERDICT FINDINGS, exit 1;
  4. negative control, rules audit: one Gene_type flipped in the final table (stage4_final) -> FINDINGS, exit 1;
  5. without --only, both audits report the species of data/species.tsv that were not run (NOT_AUDITED) and do not say CLEAN.
Needs tblastn, makeblastdb and iqtree3 on PATH (or IQTREE set), as run_pipeline.sh does with that preset. Usage: python 4_enablers/tests/test_audit_tools.py (or pytest);
exits non-zero on failure.
"""
import csv
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
E = os.path.dirname(HERE)
TOOLS = os.path.join(E, "tools")
EX = os.path.join(E, "example_data")
TABLE = "athaliana_nodes_summary_filtered.tsv"
PRESET = os.path.join(E, "presets", "method_options_brassicaceae_20261202.json")


def pipeline(d):
    work = os.path.join(d, "stage4")
    shutil.copytree(os.path.join(EX, "workdir"), work)
    # 2026-12-04: example_data/expected was rebuilt with the published preset (LINGUA v1.3.0 catalog); the default rules
    # keep the Cactus ancestors and do not reproduce it
    env = dict(os.environ, ONLY="athaliana", REMOVE_LIST="", PYTHON=sys.executable, LINGUA_OPTIONS=PRESET)
    env.pop("LINGUA_CONFIG", None)
    p = subprocess.run(["bash", os.path.join(E, "run_pipeline.sh"), work, "2", "9"], capture_output=True, text=True, env=env)
    assert p.returncode == 0, p.stdout[-2000:] + p.stderr[-2000:]
    for f in (TABLE, "athaliana_conserved_orf_removed.tsv"):
        a = open(os.path.join(work, "stage4_final", "nodes_summary_by_species", f)).read()
        assert a == open(os.path.join(EX, "expected", f)).read(), f"{f} differs from example_data/expected"
    return work


def audit(tool, work, *extra):
    env = dict(os.environ)
    env.pop("ONLY", None)
    p = subprocess.run([sys.executable, os.path.join(TOOLS, tool), work, *extra], capture_output=True, text=True, env=env)
    return p.returncode, p.stdout


def edit(path, col, new_value):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    fields = list(rows[0])
    old = rows[0][col]
    rows[0][col] = new_value(old)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return rows[0]["geneID"], old, rows[0][col]


def test_audits():
    with tempfile.TemporaryDirectory() as d:
        work = pipeline(d)
        for tool in ("audit_stage4_calls.py", "audit_stage4_rules.py"):
            rc, out = audit(tool, work, "--only", "athaliana")
            assert rc == 0 and out.rstrip().endswith("VERDICT CLEAN") and "1 of 1 species audited" in out, f"{tool}\n{out[-1500:]}"
            rc, out = audit(tool, work)
            assert rc == 1 and "NOT_AUDITED" in out and "VERDICT CLEAN" not in out, f"{tool} without --only\n{out[-800:]}"

        bad = os.path.join(d, "bad_calls")
        shutil.copytree(work, bad)
        g, old, new = edit(os.path.join(bad, "stage4_rules", "nodes_summary_by_species", TABLE), "ORF_Node",
                           lambda x: "N4" if x != "N4" else "N6")
        rc, out = audit("audit_stage4_calls.py", bad, "--only", "athaliana")
        assert rc == 1 and "VERDICT FINDINGS" in out, f"calls audit missed ORF_Node {old} -> {new} of {g}\n{out[-1500:]}"

        bad = os.path.join(d, "bad_rules")
        shutil.copytree(work, bad)
        g, old, new = edit(os.path.join(bad, "stage4_final", "nodes_summary_by_species", TABLE), "Gene_type",
                           lambda x: "PDNG" if x == "DNG" else "DNG")
        rc, out = audit("audit_stage4_rules.py", bad, "--only", "athaliana")
        assert rc == 1 and "FINDINGS" in out.splitlines()[-1] and g in out, f"rules audit missed Gene_type {old} -> {new} of {g}\n{out[-1500:]}"


if __name__ == "__main__":
    for t in (test_audits,):
        t()
        print(f"{t.__name__} PASSED")
